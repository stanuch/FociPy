"""Image preprocessing and RAW/auxiliary track separation for FociPy.

Implements Stage 1 of the FociPy pipeline:
- Enforces the *Never Mutate RAW* rule by isolating untouched fluorescence pixels
  into a read-only `(T, Y, X)` measurement track (`raw`).
- Builds a separate filtered 2D-per-frame auxiliary track (`aux`) in physical
  units (`gaussian_sigma_um`) strictly for nuclear segmentation and drift
  registration (never smoothing across the time axis `T`).
- Isolates the transmitted-light channel (`transmitted`, when available) for
  subsequent axial Z-drift quality control.
- Quantifies detector saturation (`I >= 2^b - 1`) globally or within any mask.
- Flags empty/all-zero frames (`qc_black_frames`) caused by aborted acquisitions
  or closed shutters.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
from scipy.ndimage import gaussian_filter, median_filter

from focipy.config import PipelineConfig, PreprocessingConfig, um_to_px

if TYPE_CHECKING:
    from focipy.io_utils import LifSeriesMetadata

logger = logging.getLogger(__name__)


@dataclass
class SaturationReport:
    """Detector saturation statistics across frames of a `(T, Y, X)` stack."""

    bit_depth: int
    max_possible_value: int
    saturated_pixels_per_frame: list[int]
    saturated_fraction_per_frame: list[float]
    max_saturated_fraction: float
    threshold_fraction: float
    has_saturation: bool
    qc_saturated: bool


@dataclass
class BlackFrameReport:
    """Detection of empty/all-zero frames across a `(T, Y, X)` stack."""

    black_frame_indices: list[int]
    n_black_frames: int
    total_frames: int
    max_intensity_threshold: float
    qc_black_frames: bool

    @property
    def first_black_frame(self) -> int | None:
        """Index of the earliest empty frame, or `None` if all frames have signal."""
        return self.black_frame_indices[0] if self.black_frame_indices else None


@dataclass
class PreprocessedSeries:
    """Dual-track representation of a microscopy timelapse ready for segmentation.

    Attributes:
        raw: Read-only `(T, Y, X)` untouched fluorescence pixels for quantitative
            intensity measurements.
        aux: Filtered `float32` `(T, Y, X)` auxiliary track for nuclear
            segmentation and rigid drift registration.
        transmitted: Read-only `(T, Y, X)` transmitted-light/DIC channel for
            Z-drift QC, or `None` if unavailable.
        pixel_size_um: Resolved physical pixel scale `[µm/px]`.
        gaussian_sigma_px: Gaussian smoothing sigma `[px]` applied to `aux`
            (`0.0` if Gaussian filtering was disabled).
        pre_bleach_frames: Number of pre-irradiation frames (`0` if unknown).
        saturation: Frame-level saturation QC report computed on `raw`.
        black_frames: Empty/all-zero frame QC report computed on `raw`.
    """

    raw: np.ndarray
    aux: np.ndarray
    transmitted: np.ndarray | None
    pixel_size_um: float
    gaussian_sigma_px: float
    pre_bleach_frames: int
    saturation: SaturationReport
    black_frames: BlackFrameReport


def ensure_tcyx(frames: np.ndarray) -> np.ndarray:
    """Normalize a 2D `(Y, X)`, 3D `(T, Y, X)`, or 4D `(T, C, Y, X)` array to 4D."""
    arr = np.asarray(frames)
    if arr.ndim == 4:
        return arr
    if arr.ndim == 3:
        return arr[:, np.newaxis, :, :]
    if arr.ndim == 2:
        return arr[np.newaxis, np.newaxis, :, :]
    raise ValueError(
        f"Expected a 2D, 3D, or 4D image array, got shape {arr.shape} (ndim={arr.ndim})"
    )


def infer_bit_depth(array: np.ndarray, bit_depth: int | None = None) -> int:
    """Determine detector bit depth from explicit metadata or NumPy dtype."""
    if bit_depth is not None and bit_depth > 0:
        return int(bit_depth)
    if np.issubdtype(array.dtype, np.integer):
        return int(np.iinfo(array.dtype).bits)
    max_val = float(np.nanmax(array)) if array.size > 0 else 0.0
    if max_val <= 255.0:
        return 8
    if max_val <= 4095.0:
        return 12
    return 16


def check_saturation(
    raw_frames: np.ndarray,
    bit_depth: int | None = None,
    mask: np.ndarray | None = None,
    max_fraction: float = 0.01,
) -> SaturationReport:
    """Compute per-frame detector saturation statistics on `(T, Y, X)` raw pixels.

    Args:
        raw_frames: Raw fluorescence stack with shape `(T, Y, X)` (or single 2D
            frame `(Y, X)`).
        bit_depth: Detector bit depth (e.g. `8`, `12`, `16`). Inferred from
            dtype if omitted.
        mask: Optional boolean mask with shape `(Y, X)` or `(T, Y, X)` to restrict
            the saturation check (for example, to an ROI or nucleus mask).
        max_fraction: Maximum tolerated fraction of saturated pixels before
            raising `qc_saturated = True`.
    """
    arr = np.asarray(raw_frames)
    if arr.ndim == 2:
        arr = arr[np.newaxis, :, :]
    if arr.ndim != 3:
        raise ValueError(f"Expected `(T, Y, X)` or `(Y, X)` array, got {arr.shape}")

    bits = infer_bit_depth(arr, bit_depth=bit_depth)
    sat_val = (1 << bits) - 1

    n_t, ny, nx = arr.shape
    mask_3d: np.ndarray | None = None
    if mask is not None:
        m = np.asarray(mask, dtype=bool)
        if m.ndim == 2 and m.shape == (ny, nx):
            mask_3d = np.broadcast_to(m, (n_t, ny, nx))
        elif m.ndim == 3 and m.shape == (n_t, ny, nx):
            mask_3d = m
        else:
            raise ValueError(
                f"Mask shape {m.shape} does not match frame shape {(n_t, ny, nx)}"
            )

    sat_counts: list[int] = []
    sat_fracs: list[float] = []
    for t in range(n_t):
        frame = arr[t]
        if mask_3d is not None:
            region = frame[mask_3d[t]]
        else:
            region = frame.ravel()

        total = int(region.size)
        if total == 0:
            sat_counts.append(0)
            sat_fracs.append(0.0)
            continue

        count = int(np.count_nonzero(region >= sat_val))
        sat_counts.append(count)
        sat_fracs.append(count / total)

    max_frac = max(sat_fracs, default=0.0)
    return SaturationReport(
        bit_depth=bits,
        max_possible_value=sat_val,
        saturated_pixels_per_frame=sat_counts,
        saturated_fraction_per_frame=sat_fracs,
        max_saturated_fraction=max_frac,
        threshold_fraction=max_fraction,
        has_saturation=any(c > 0 for c in sat_counts),
        qc_saturated=max_frac > max_fraction,
    )


def check_black_frames(
    raw_frames: np.ndarray,
    max_intensity_threshold: float = 0.0,
) -> BlackFrameReport:
    """Detect empty or all-zero frames in a `(T, Y, X)` raw fluorescence stack.

    Aborted Leica LAS AF FRAP acquisitions often leave unrecorded trailing
    frames zero-filled in the `.lif` container. Flagging them early prevents
    spurious drops in normalized kinetic traces.

    Args:
        raw_frames: Raw fluorescence stack `(T, Y, X)` (or single 2D `(Y, X)`).
        max_intensity_threshold: Frames whose maximum pixel value is `<=` this
            threshold are marked as black frames (default `0.0`).
    """
    arr = np.asarray(raw_frames)
    if arr.ndim == 2:
        arr = arr[np.newaxis, :, :]
    if arr.ndim != 3:
        raise ValueError(f"Expected `(T, Y, X)` or `(Y, X)` array, got {arr.shape}")

    n_t = arr.shape[0]
    black_indices = [
        t
        for t in range(n_t)
        if arr[t].size == 0 or float(np.nanmax(arr[t])) <= max_intensity_threshold
    ]
    return BlackFrameReport(
        black_frame_indices=black_indices,
        n_black_frames=len(black_indices),
        total_frames=n_t,
        max_intensity_threshold=max_intensity_threshold,
        qc_black_frames=len(black_indices) > 0,
    )


def build_auxiliary_track(
    frames_tyx: np.ndarray,
    pixel_size_um: float,
    config: PreprocessingConfig,
) -> tuple[np.ndarray, float]:
    """Build a 2D-filtered `float32` auxiliary track without temporal smoothing.

    Applies optional 3×3 spatial median filtering (hot-pixel suppression) and
    2D Gaussian smoothing using `config.gaussian_sigma_um` converted to pixels.
    """
    if frames_tyx.ndim != 3:
        raise ValueError(f"Expected `(T, Y, X)` array, got {frames_tyx.shape}")

    aux = frames_tyx.astype(np.float32, copy=True)
    sigma_px = (
        um_to_px(config.gaussian_sigma_um, pixel_size_um)
        if config.apply_gaussian_aux and config.gaussian_sigma_um > 0
        else 0.0
    )

    for t in range(aux.shape[0]):
        frame = aux[t]
        if config.apply_median_aux:
            frame = median_filter(frame, size=3)
        if sigma_px > 0:
            frame = gaussian_filter(frame, sigma=sigma_px)
        aux[t] = frame

    return aux, sigma_px


def build_pre_bleach_reference(
    aux_frames: np.ndarray,
    pre_bleach_frames: int = 0,
) -> np.ndarray:
    """Compute a robust 2D pre-irradiation reference frame for nuclear segmentation.

    Uses the pixel-wise median across all pre-bleach frames when available,
    falling back to the first frame (`t = 0`) for post-only recordings.
    """
    if aux_frames.ndim != 3 or aux_frames.shape[0] == 0:
        raise ValueError(
            f"Expected non-empty `(T, Y, X)` array, got {aux_frames.shape}"
        )

    n_pre = min(max(int(pre_bleach_frames), 0), aux_frames.shape[0])
    if n_pre > 1:
        return np.median(aux_frames[:n_pre], axis=0).astype(np.float32)
    return aux_frames[0].astype(np.float32, copy=True)


def preprocess_timelapse(
    frames: np.ndarray,
    config: PipelineConfig | None = None,
    meta: LifSeriesMetadata | None = None,
    pixel_size_um: float | None = None,
    bit_depth: int | None = None,
) -> PreprocessedSeries:
    """Split a `(T, C, Y, X)` timelapse into read-only RAW, filtered AUX, and Ch1.

    Args:
        frames: Input image array (2D, 3D, or 4D `(T, C, Y, X)`).
        config: Pipeline configuration. Defaults to `PipelineConfig()`.
        meta: Optional `LifSeriesMetadata` providing pixel size, bit depth, and
            `pre_bleach_frames`.
        pixel_size_um: Optional explicit pixel size `[µm/px]` overriding `meta`.
        bit_depth: Optional explicit bit depth overriding `meta` and dtype.

    Returns:
        `PreprocessedSeries` containing untouched read-only `raw`, filtered
        `aux`, optional `transmitted` channel, and global `SaturationReport`.
    """
    cfg = config if config is not None else PipelineConfig()
    stack = ensure_tcyx(frames)
    n_t, n_c, ny, nx = stack.shape

    if not (0 <= cfg.protein_channel < n_c):
        raise IndexError(
            f"protein_channel={cfg.protein_channel} out of range for {n_c} channels"
        )
    if not (0 <= cfg.segmentation_channel < n_c):
        raise IndexError(
            f"segmentation_channel={cfg.segmentation_channel} out of range "
            f"for {n_c} channels"
        )

    raw_px_um = (
        pixel_size_um
        if pixel_size_um is not None
        else (meta.pixel_size_um if meta is not None else None)
    )
    resolved_px_um = cfg.resolve_pixel_size_um(raw_px_um)
    resolved_bits = (
        bit_depth
        if bit_depth is not None
        else (meta.bit_depth if meta is not None else None)
    )
    pre_frames = meta.pre_bleach_frames if meta is not None else 0

    # Untouched measurement track (explicit read-only copy prevents accidental edits)
    raw = np.array(stack[:, cfg.protein_channel, :, :], copy=True)
    raw.setflags(write=False)

    # Filtered auxiliary track for segmentation and registration
    seg_source = stack[:, cfg.segmentation_channel, :, :]
    aux, sigma_px = build_auxiliary_track(
        seg_source, pixel_size_um=resolved_px_um, config=cfg.preprocessing
    )

    # Transmitted light channel for Z-drift QC (if present and configured)
    transmitted: np.ndarray | None = None
    if cfg.transmitted_channel is not None and 0 <= cfg.transmitted_channel < n_c:
        transmitted = np.array(stack[:, cfg.transmitted_channel, :, :], copy=True)
        transmitted.setflags(write=False)

    saturation = check_saturation(
        raw,
        bit_depth=resolved_bits,
        max_fraction=cfg.preprocessing.saturation_max_fraction,
    )
    black_frames = check_black_frames(raw)
    if black_frames.qc_black_frames:
        logger.warning(
            "Detected %d/%d empty/black frame(s) starting at frame %d "
            "(qc_black_frames=True)",
            black_frames.n_black_frames,
            black_frames.total_frames,
            black_frames.first_black_frame,
        )

    logger.info(
        "Preprocessed timelapse (%d×%d×%d, px=%.4f µm) | aux sigma=%.2f px | "
        "transmitted=%s | max_sat=%.4f%% (qc_saturated=%s) | "
        "black_frames=%d (qc_black_frames=%s)",
        n_t,
        ny,
        nx,
        resolved_px_um,
        sigma_px,
        transmitted is not None,
        saturation.max_saturated_fraction * 100.0,
        saturation.qc_saturated,
        black_frames.n_black_frames,
        black_frames.qc_black_frames,
    )

    return PreprocessedSeries(
        raw=raw,
        aux=aux,
        transmitted=transmitted,
        pixel_size_um=resolved_px_um,
        gaussian_sigma_px=sigma_px,
        pre_bleach_frames=pre_frames,
        saturation=saturation,
        black_frames=black_frames,
    )

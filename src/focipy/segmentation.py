"""Nuclear, endogenous-foci, and conservative background segmentation for FociPy.

Implements Stage 2 of the FociPy pipeline:
- Operates on the pre-irradiation reference frame (`t_pre`) from the auxiliary
  track so photobleaching or 53BP1 condensation never erodes nuclear boundaries.
- Detects and masks pre-existing endogenous foci (e.g. G1 53BP1 nuclear bodies)
  per connected nucleus using robust median/MAD statistics, clipping them before
  computing the nuclear threshold.
- Segments cell nuclei directly from the protein fluorescence channel (no DAPI
  required) using Li or Otsu thresholding + hole filling (nucleoli) + smoothed
  Euclidean distance Watershed + physical area filtering (`µm²`).
- Builds a conservative background mask by sensitively detecting ALL luminous
  objects in the FOV and applying exact Euclidean buffer dilation (`bg_dilation_um`).
- Assigns laser microirradiation coordinates (`BLEACH_POINT`) to segmented
  nuclei and identifies un-irradiated control nuclei in the same FOV.
"""

from __future__ import annotations

import logging
import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np
from scipy import ndimage as ndi
from skimage import filters, measure, morphology, segmentation
from skimage.feature import peak_local_max

from focipy.config import PipelineConfig, SegmentationConfig, um2_to_px2, um_to_px
from focipy.preprocessing import PreprocessedSeries, build_pre_bleach_reference

if TYPE_CHECKING:
    from focipy.io_utils import LaserCoordinate

logger = logging.getLogger(__name__)

_MAD_SCALE = 1.4826
_CROWDED_FOV_BG_MIN_FRACTION = 0.05


@dataclass
class NucleusInfo:
    """Morphometric and assignment summary for a single segmented nucleus."""

    label_id: int
    area_px: int
    area_um2: float
    centroid_yx: tuple[float, float]
    touches_border: bool
    is_irradiated: bool = False
    assigned_rois: list[str] = field(default_factory=list)


@dataclass
class LaserRoiAssignment:
    """Mapping between a laser microirradiation target and segmented nuclei."""

    roi_name: str
    x_px: float
    y_px: float
    nucleus_id: int | None
    qc_outside_nucleus: bool
    qc_preexisting_focus_at_roi: bool


@dataclass
class SegmentationResult:
    """Outputs of Stage 2 static pre-bleach segmentation."""

    pre_bleach_ref: np.ndarray
    nuclei_labels: np.ndarray
    endogenous_mask: np.ndarray
    background_mask: np.ndarray
    crowded_fov: bool
    nuclei: list[NucleusInfo]
    roi_assignments: list[LaserRoiAssignment]
    control_nucleus_ids: list[int]
    threshold_value: float
    method: str

    @property
    def n_nuclei(self) -> int:
        return len(self.nuclei)

    @property
    def irradiated_nucleus_ids(self) -> list[int]:
        return [n.label_id for n in self.nuclei if n.is_irradiated]


def _robust_median_mad(values: np.ndarray) -> tuple[float, float]:
    """Return `(median, scaled_mad)` for a 1D sample of intensities."""
    if values.size == 0:
        return 0.0, 0.0
    med = float(np.median(values))
    mad = float(np.median(np.abs(values - med))) * _MAD_SCALE
    return med, mad


def _compute_threshold(image: np.ndarray, method: str) -> float:
    """Compute global Li or Otsu threshold with flat-image protection."""
    lo, hi = float(np.min(image)), float(np.max(image))
    if hi - lo < 1e-6:
        return hi + 1.0

    # Clip extreme top 0.5% tail so isolated hot spots cannot pull Otsu upward
    p995 = float(np.percentile(image, 99.5))
    clipped = np.clip(image, lo, max(p995, lo + 1e-3))

    if method.startswith("otsu"):
        return float(filters.threshold_otsu(clipped))
    return float(filters.threshold_li(clipped))


def detect_endogenous_foci(
    ref_image: np.ndarray,
    rough_foreground: np.ndarray,
    mad_threshold: float = 3.5,
    min_focus_px: int = 4,
    max_focus_fraction: float = 0.20,
) -> tuple[np.ndarray, np.ndarray]:
    """Detect pre-existing bright foci (e.g. G1 53BP1-NB) inside each rough nucleus.

    Evaluates robust `(median, MAD)` *per connected component* so a bright
    high-expressing cell next to a dim cell is never misclassified as an
    endogenous focus.

    Returns:
        `(endogenous_mask, winsorized_image)` where bright endogenous spots are
        clipped to `median + 2 * MAD` in `winsorized_image` for clean nuclear
        thresholding.
    """
    endo_mask = np.zeros(ref_image.shape, dtype=bool)
    winsorized = ref_image.astype(np.float32, copy=True)

    labeled_rough = np.asarray(measure.label(rough_foreground), dtype=np.int32)
    for region in measure.regionprops(labeled_rough):
        if region.area < 20:
            continue
        comp_mask = labeled_rough == region.label
        vals = ref_image[comp_mask]
        med, sigma_mad = _robust_median_mad(vals)
        if sigma_mad <= 1e-6:
            continue

        cutoff = med + mad_threshold * sigma_mad
        cand = comp_mask & (ref_image > cutoff)
        if not np.any(cand):
            continue

        # Keep only compact localized bright spots (>= min_focus_px and <20% of cell)
        cand_labels = np.asarray(measure.label(cand), dtype=np.int32)
        max_spot_px = max(min_focus_px, int(region.area * max_focus_fraction))
        for spot in measure.regionprops(cand_labels):
            if min_focus_px <= spot.area <= max_spot_px:
                spot_mask = cand_labels == spot.label
                endo_mask |= spot_mask
                winsorized[spot_mask] = min(med + 2.0 * sigma_mad, cutoff)

    return endo_mask, winsorized


def filter_nuclei_by_area(
    labeled_mask: np.ndarray,
    min_area_px: float,
    max_area_px: float,
) -> np.ndarray:
    """Remove labeled regions outside `[min_area_px, max_area_px]` and relabel 1..N."""
    filtered = np.zeros_like(labeled_mask, dtype=np.int32)
    next_id = 1
    for region in measure.regionprops(labeled_mask):
        if min_area_px <= region.area <= max_area_px:
            filtered[labeled_mask == region.label] = next_id
            next_id += 1
    return filtered


def segment_nuclei_classic(
    image: np.ndarray,
    pixel_size_um: float,
    config: SegmentationConfig,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Segment nuclei via Li/Otsu thresholding, hole filling, and Watershed.

    Returns:
        `(nuclei_labels, raw_foreground_mask, threshold_value)`.
    """
    thresh = _compute_threshold(image, config.method)
    raw_fg = image > thresh

    if not np.any(raw_fg):
        return np.zeros(image.shape, dtype=np.int32), raw_fg, thresh

    min_area_px = um2_to_px2(config.min_nucleus_area_um2, pixel_size_um)
    max_area_px = um2_to_px2(config.max_nucleus_area_um2, pixel_size_um)

    # Remove tiny noise specks, fill dark nucleoli, smooth ragged edges
    speck_limit = max(4, int(round(0.1 * min_area_px)))
    cleaned = morphology.remove_small_objects(raw_fg, max_size=max(1, speck_limit - 1))
    filled = np.asarray(ndi.binary_fill_holes(cleaned), dtype=bool)

    open_radius_px = max(1, int(round(um_to_px(0.20, pixel_size_um))))
    opened = morphology.opening(filled, footprint=morphology.disk(open_radius_px))

    if not np.any(opened):
        return np.zeros(image.shape, dtype=np.int32), raw_fg, thresh

    # Split touching nuclei via smoothed Euclidean distance Watershed
    distance = np.asarray(ndi.distance_transform_edt(opened), dtype=np.float64)
    dist_sigma = max(1.0, um_to_px(0.4, pixel_size_um))
    distance_smooth = ndi.gaussian_filter(distance, sigma=dist_sigma)

    min_dist_px = max(
        1,
        int(round(um_to_px(config.min_nucleus_distance_um, pixel_size_um))),
    )
    peak_coords = peak_local_max(
        distance_smooth,
        min_distance=min_dist_px,
        labels=opened.astype(np.int32),
    )

    if len(peak_coords) == 0:
        labeled = np.asarray(measure.label(opened), dtype=np.int32)
    else:
        marker_mask = np.zeros(image.shape, dtype=bool)
        marker_mask[tuple(peak_coords.T)] = True
        markers = np.asarray(measure.label(marker_mask), dtype=np.int32)
        labeled = np.asarray(
            segmentation.watershed(-distance_smooth, markers, mask=opened),
            dtype=np.int32,
        )

    filtered = filter_nuclei_by_area(
        labeled, min_area_px=min_area_px, max_area_px=max_area_px
    )
    return filtered, raw_fg, thresh


def segment_nuclei_cellpose(
    image: np.ndarray,
    pixel_size_um: float,
    config: SegmentationConfig,
    model_type: str = "nuclei",
) -> tuple[np.ndarray, np.ndarray, float]:
    """Optional deep-learning nuclear segmentation using Cellpose."""
    try:
        from cellpose import models  # type: ignore[import-not-found]
    except ImportError as exc:
        raise ImportError(
            "Cellpose is not installed. Install it via `pip install cellpose` "
            "or set `segmentation.method` to 'li_watershed' or 'otsu_watershed'."
        ) from exc

    # Estimate typical HeLa nuclear diameter (~14 µm) in pixels
    diameter_px = um_to_px(14.0, pixel_size_um)
    model = models.Cellpose(model_type=model_type)
    masks, _, _, _ = model.eval(image, diameter=diameter_px, channels=[0, 0])
    raw_fg = masks > 0
    min_area_px = um2_to_px2(config.min_nucleus_area_um2, pixel_size_um)
    max_area_px = um2_to_px2(config.max_nucleus_area_um2, pixel_size_um)
    filtered = filter_nuclei_by_area(
        masks.astype(np.int32), min_area_px=min_area_px, max_area_px=max_area_px
    )
    return filtered, raw_fg, 0.0


def compute_background_mask(
    ref_image: np.ndarray,
    all_foreground_mask: np.ndarray,
    pixel_size_um: float,
    bg_dilation_um: float = 2.0,
) -> tuple[np.ndarray, bool]:
    """Build a conservative background mask excluding all dilated luminous objects.

    Combines the segmentation foreground with a sensitive low-threshold detector
    (`median + max(3.0 * MAD, 1.5)` on ADC counts) so dim neighboring cells and
    diffraction halos are excluded without collapsing on 1-level quantization
    noise before taking the background median `I_bg(t)`.

    Uses exact Euclidean distance transform (`distance_transform_edt <= r_buf`)
    for fast O(N) dilation independent of pixel scale.
    """
    # Estimate background-dominated median/MAD using lower 70% of intensities
    p70 = float(np.percentile(ref_image, 70))
    low_vals = ref_image[ref_image <= p70]
    bg_med, bg_mad = _robust_median_mad(low_vals)

    sensitive_fg = np.zeros(ref_image.shape, dtype=bool)
    # Apply a 1.5-count floor on integer-scale ADC images (8/12/16-bit) so
    # 1-level digitization noise on low-offset frames does not collapse MAD.
    quantization_floor = 1.5 if float(np.max(ref_image)) > 10.0 else 0.0
    margin = max(3.0 * bg_mad, quantization_floor)
    if margin > 1e-6:
        sensitive_fg = ref_image > (bg_med + margin)
        # Drop isolated 1-pixel noise specks before dilation
        sensitive_fg = morphology.opening(sensitive_fg, footprint=morphology.disk(1))

    all_objects = all_foreground_mask | sensitive_fg
    if not np.any(all_objects):
        return np.ones(ref_image.shape, dtype=bool), False

    buf_px = max(1.0, um_to_px(bg_dilation_um, pixel_size_um))
    dist_from_objects = np.asarray(
        ndi.distance_transform_edt(~all_objects), dtype=np.float64
    )
    dilated_objects = dist_from_objects <= buf_px

    bg_mask = ~dilated_objects
    crowded = float(np.mean(bg_mask)) < _CROWDED_FOV_BG_MIN_FRACTION
    return bg_mask, crowded


def assign_rois_to_nuclei(
    nuclei_labels: np.ndarray,
    endogenous_mask: np.ndarray,
    laser_coordinates: Sequence[LaserCoordinate],
    pixel_size_um: float,
    check_radius_um: float = 0.5,
) -> tuple[list[NucleusInfo], list[LaserRoiAssignment], list[int]]:
    """Map laser hit points to segmented nuclei and identify control nuclei."""
    ny, nx = nuclei_labels.shape
    px_area_um2 = pixel_size_um**2

    nuclei_map: dict[int, NucleusInfo] = {}
    for region in measure.regionprops(nuclei_labels):
        min_r, min_c, max_r, max_c = region.bbox
        touches_border = min_r == 0 or min_c == 0 or max_r >= ny or max_c >= nx
        cy, cx = region.centroid
        nuclei_map[region.label] = NucleusInfo(
            label_id=int(region.label),
            area_px=int(region.area),
            area_um2=round(float(region.area) * px_area_um2, 2),
            centroid_yx=(round(float(cy), 2), round(float(cx), 2)),
            touches_border=touches_border,
        )

    r_check_px = max(1.0, um_to_px(check_radius_um, pixel_size_um))
    yy, xx = np.ogrid[:ny, :nx]
    assignments: list[LaserRoiAssignment] = []

    for pt in laser_coordinates:
        if math.isnan(pt.x_px) or math.isnan(pt.y_px):
            assignments.append(
                LaserRoiAssignment(
                    roi_name=pt.name,
                    x_px=pt.x_px,
                    y_px=pt.y_px,
                    nucleus_id=None,
                    qc_outside_nucleus=True,
                    qc_preexisting_focus_at_roi=False,
                )
            )
            continue

        ix = int(round(pt.x_px))
        iy = int(round(pt.y_px))
        in_bounds = 0 <= iy < ny and 0 <= ix < nx
        nuc_id: int | None = None
        if in_bounds:
            lbl = int(nuclei_labels[iy, ix])
            if lbl > 0:
                nuc_id = lbl

        outside = nuc_id is None
        preexisting_at_roi = False
        if in_bounds and np.any(endogenous_mask):
            spot_disk = (xx - pt.x_px) ** 2 + (yy - pt.y_px) ** 2 <= r_check_px**2
            preexisting_at_roi = bool(np.any(endogenous_mask & spot_disk))

        if nuc_id is not None and nuc_id in nuclei_map:
            nuclei_map[nuc_id].is_irradiated = True
            nuclei_map[nuc_id].assigned_rois.append(pt.name)

        assignments.append(
            LaserRoiAssignment(
                roi_name=pt.name,
                x_px=pt.x_px,
                y_px=pt.y_px,
                nucleus_id=nuc_id,
                qc_outside_nucleus=outside,
                qc_preexisting_focus_at_roi=preexisting_at_roi,
            )
        )

    nuclei_list = [nuclei_map[k] for k in sorted(nuclei_map)]
    control_ids = [
        n.label_id for n in nuclei_list if not n.is_irradiated and not n.touches_border
    ]
    return nuclei_list, assignments, control_ids


def segment_series(
    preproc: PreprocessedSeries,
    config: PipelineConfig | None = None,
    laser_coordinates: Sequence[LaserCoordinate] = (),
) -> SegmentationResult:
    """Run full Stage 2 static pre-bleach segmentation on a `PreprocessedSeries`.

    Steps:
    1. Build robust median pre-bleach reference frame (`t_pre`) from `preproc.aux`.
    2. Apply residual Gaussian smoothing if `segmentation.gaussian_sigma_um`
       exceeds the auxiliary preprocessing sigma.
    3. Detect and Winsorize pre-existing endogenous foci (`M_endo`, e.g. 53BP1-NB)
       per rough nucleus so bright spots do not bias nuclear thresholding.
    4. Segment nuclei (`li_watershed`, `otsu_watershed`, or `cellpose`) and filter
       by physical nuclear area (`µm²`).
    5. Compute conservative background mask (`M_bg`) outside dilated all-objects.
    6. Assign laser hit points (`BLEACH_POINT`) to segmented nuclei and identify
       un-irradiated control nuclei.
    """
    cfg = config if config is not None else PipelineConfig()
    seg_cfg = cfg.segmentation
    px_um = preproc.pixel_size_um

    ref = build_pre_bleach_reference(preproc.aux, preproc.pre_bleach_frames)

    # Apply only residual smoothing if segmentation sigma > auxiliary sigma
    target_sigma_px = um_to_px(seg_cfg.gaussian_sigma_um, px_um)
    if target_sigma_px > preproc.gaussian_sigma_px + 1e-3:
        residual = math.sqrt(
            max(0.0, target_sigma_px**2 - preproc.gaussian_sigma_px**2)
        )
        ref_for_seg = ndi.gaussian_filter(ref, sigma=residual).astype(np.float32)
    else:
        ref_for_seg = ref

    # Pre-existing endogenous foci detection & clipping (before final thresholding)
    if seg_cfg.mask_endogenous_foci:
        rough_thresh = _compute_threshold(ref_for_seg, seg_cfg.method)
        rough_fg = np.asarray(
            ndi.binary_fill_holes(ref_for_seg > rough_thresh), dtype=bool
        )
        endo_mask, ref_clipped = detect_endogenous_foci(
            ref_for_seg,
            rough_fg,
            mad_threshold=seg_cfg.endogenous_mad_threshold,
        )
    else:
        endo_mask = np.zeros(ref_for_seg.shape, dtype=bool)
        ref_clipped = ref_for_seg

    # Segment nuclei
    method = seg_cfg.method.lower()
    if method == "cellpose":
        nuclei_labels, raw_fg, thresh_val = segment_nuclei_cellpose(
            ref_clipped, pixel_size_um=px_um, config=seg_cfg
        )
    elif method in {"li_watershed", "otsu_watershed"}:
        nuclei_labels, raw_fg, thresh_val = segment_nuclei_classic(
            ref_clipped, pixel_size_um=px_um, config=seg_cfg
        )
    else:
        raise ValueError(
            f"Unknown segmentation method: '{seg_cfg.method}'. "
            "Supported: 'li_watershed', 'otsu_watershed', 'cellpose'."
        )

    # Restrict endogenous mask strictly to valid segmented nuclei
    endo_mask = endo_mask & (nuclei_labels > 0)

    # Conservative background mask
    bg_mask, crowded_fov = compute_background_mask(
        ref_for_seg,
        all_foreground_mask=raw_fg | (nuclei_labels > 0),
        pixel_size_um=px_um,
        bg_dilation_um=seg_cfg.bg_dilation_um,
    )

    # Assign laser ROIs and identify control nuclei
    nuclei_info, roi_assignments, control_ids = assign_rois_to_nuclei(
        nuclei_labels=nuclei_labels,
        endogenous_mask=endo_mask,
        laser_coordinates=laser_coordinates,
        pixel_size_um=px_um,
        check_radius_um=0.5 * cfg.kinetics.roi_radius_um,
    )

    logger.info(
        "Segmented %d nuclei (%d irradiated, %d controls) | method=%s | "
        "thresh=%.2f | bg_frac=%.1f%% (crowded=%s) | endo_px=%d",
        len(nuclei_info),
        sum(n.is_irradiated for n in nuclei_info),
        len(control_ids),
        method,
        thresh_val,
        float(np.mean(bg_mask)) * 100.0,
        crowded_fov,
        int(np.count_nonzero(endo_mask)),
    )

    return SegmentationResult(
        pre_bleach_ref=ref,
        nuclei_labels=nuclei_labels,
        endogenous_mask=endo_mask,
        background_mask=bg_mask,
        crowded_fov=crowded_fov,
        nuclei=nuclei_info,
        roi_assignments=roi_assignments,
        control_nucleus_ids=control_ids,
        threshold_value=thresh_val,
        method=method,
    )

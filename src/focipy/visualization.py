"""Interactive viewers for `.lif` timelapse series.

Napari is the preferred backend; a Matplotlib fallback is used when Napari is
not installed. Both draw the laser target points and the circular measurement
ROI on top of the image channels.

Two modes are available:
- browser: one window, one series in memory at a time, Prev/Next navigation
  (the Napari version also shows a thumbnail gallery of all series);
- grid: several series side by side for comparison.
"""

from __future__ import annotations

import importlib
import importlib.util
import logging
import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from focipy.config import PipelineConfig
from focipy.io_utils import (
    LifSeriesMetadata,
    find_series,
    load_lif_series,
    parse_lif_metadata,
)
from focipy.preprocessing import preprocess_timelapse
from focipy.segmentation import SegmentationResult, segment_series

logger = logging.getLogger(__name__)

DEFAULT_GRID_LIMIT = 6
DEFAULT_CHANNEL_NAMES = ("Fluorescence (protein)", "Transmitted light")
DEFAULT_CHANNEL_COLORMAPS = ("magma", "gray")
LASER_COLOR = "lime"

_MPL_COLORMAPS = ("magma", "gray", "viridis", "inferno")
# Offset (y, x) of the point labels from the laser cross, in screen pixels.
_LABEL_OFFSET = np.array([-10, 12])
# A few frames after the bleach recruitment is already visible, which makes
# the thumbnails more informative than the first frame.
_THUMBNAIL_FRAMES_AFTER_BLEACH = 5


# Formatting helpers


def _pixel_size_label(meta: LifSeriesMetadata) -> str:
    if not meta.pixel_size_um:
        return "N/A"
    return f"{meta.pixel_size_um * 1000:.1f} nm/px"


def _phase_label(meta: LifSeriesMetadata, frame: int) -> str:
    """Name the FRAP phase a frame belongs to (PRE-BLEACH, Pb1, Pb2, ...)."""
    is_frap = (
        meta.pre_bleach_frames > 0
        or bool(meta.laser_coordinates)
        or meta.is_merged
        or "frap" in meta.name.lower()
    )
    if not is_frap:
        return ""
    if frame < meta.pre_bleach_frames:
        return "PRE-BLEACH"
    if len(meta.sub_series_frame_counts) <= 1:
        return "POST-BLEACH"
    # The first sub-series holds pre-bleach + Pb1; each merged sibling adds
    # one more phase (Pb2, Pb3, ...).
    phase_end = 0
    for phase_number, n_frames in enumerate(meta.sub_series_frame_counts, start=1):
        phase_end += n_frames
        if frame < phase_end:
            return f"POST-BLEACH (Pb{phase_number})"
    return f"POST-BLEACH (Pb{len(meta.sub_series_frame_counts)})"


def _frame_time_label(meta: LifSeriesMetadata, frame: int) -> str:
    if 0 <= frame < len(meta.frame_times_s):
        return f"t = {meta.frame_times_s[frame]:.2f} s"
    return ""


def _frame_status_summary(meta: LifSeriesMetadata, frame: int) -> str:
    """Format `Frame k/N`, plus timestamp and FRAP phase when available."""
    parts = [f"Frame {frame + 1}/{meta.size_t}"]
    time_label = _frame_time_label(meta, frame)
    if time_label:
        parts.append(time_label)
    phase = _phase_label(meta, frame)
    if phase:
        parts.append(phase)
    return " | ".join(parts)


def _format_hud_text(meta: LifSeriesMetadata, frame: int = 0) -> str:
    """Multi-line acquisition summary shown in the top-left corner of Napari."""
    fov = (
        f"{meta.fov_width_um:.1f}×{meta.fov_height_um:.1f} µm"
        if meta.fov_width_um and meta.fov_height_um
        else "N/A"
    )
    bits = f" ({meta.bit_depth}-bit)" if meta.bit_depth else ""
    zoom = f" | Zoom: {meta.zoom:g}×" if meta.zoom else ""

    laser_parts: list[str] = []
    if meta.bleach_laser_nm:
        pct = f" ({meta.bleach_laser_pct:g}%)" if meta.bleach_laser_pct else ""
        laser_parts.append(f"Bleach: {meta.bleach_laser_nm} nm{pct}")
    if meta.bleach_duration_ms:
        laser_parts.append(f"Pulse: {meta.bleach_duration_ms:.0f} ms")
    if meta.n_irradiated_cells:
        laser_parts.append(f"ROIs: {meta.n_irradiated_cells}")

    lines = [
        f"[{meta.index_label}] {meta.full_path}",
        (
            f"Res: {meta.size_x}×{meta.size_y} px{bits} | "
            f"FOV: {fov} | Scale: {_pixel_size_label(meta)}{zoom}"
        ),
        _frame_status_summary(meta, frame),
    ]
    if laser_parts:
        lines.append(" | ".join(laser_parts))
    return "\n".join(lines)


def _series_thumbnail_caption(meta: LifSeriesMetadata) -> str:
    short_name = meta.parent_name or meta.name
    if len(short_name) > 16:
        short_name = short_name[:15] + "…"
    n_rois = meta.n_irradiated_cells
    rois = f"{n_rois} ROI" if n_rois == 1 else f"{n_rois} ROIs"
    return f"[{meta.index_label}] {short_name}\n{meta.size_t} fr | {rois}"


# Series selection


def _parse_series_selectors(
    series: int | str | Sequence[int | str] | None,
) -> list[int | str]:
    """Flatten `3`, `"3,9"`, `["3", "name"]` etc. into a flat list of selectors.

    Purely numeric strings become ints (indices); anything else is a name.
    """
    if series is None:
        return []
    items = [series] if isinstance(series, (int, str)) else list(series)
    selectors: list[int | str] = []
    for item in items:
        if isinstance(item, int):
            selectors.append(item)
            continue
        for part in item.split(","):
            part = part.strip()
            if part:
                selectors.append(int(part) if part.isdigit() else part)
    return selectors


def resolve_lif_series(
    path: str | Path,
    series: int | str | Sequence[int | str] | None = None,
    include_static: bool = False,
    merge_pb_series: bool = True,
    keep_all_for_browser: bool = True,
) -> tuple[list[LifSeriesMetadata], int]:
    """Turn user series selectors into `(series_to_show, start_position)`.

    - `series=None`: all timelapse series (all non-snapshot series if
      `include_static=True` or the file has no timelapses).
    - One selector matching one series with `keep_all_for_browser=True`: the
      full list, with `start_position` pointing at the requested series, so the
      browser can still navigate to the others.
    - Otherwise: only the matching series, deduplicated, in the requested order.
    """
    path = Path(path)
    all_series = parse_lif_metadata(
        path,
        exclude_snapshots=True,
        only_timelapse=False,
        merge_pb_series=merge_pb_series,
    )
    if not all_series:
        raise ValueError(f"No valid non-snapshot series found in {path.name}")

    timelapses = [s for s in all_series if s.is_timelapse]
    default_pool = all_series if (include_static or not timelapses) else timelapses

    selectors = _parse_series_selectors(series)
    if not selectors:
        return default_pool, 0

    selected: list[LifSeriesMetadata] = []
    seen: set[int] = set()
    for selector in selectors:
        matches = find_series(all_series, selector)
        if not matches:
            if isinstance(selector, int):
                raise IndexError(f"Series index {selector} not found in {path.name}")
            raise KeyError(f"Series '{selector}' not found in {path.name}")
        for meta in matches:
            if meta.index not in seen:
                selected.append(meta)
                seen.add(meta.index)

    if len(selectors) == 1 and len(selected) == 1 and keep_all_for_browser:
        target = selected[0]
        pool_indices = [m.index for m in default_pool]
        if target.index in pool_indices:
            return list(default_pool), pool_indices.index(target.index)
        # e.g. a static image requested explicitly while the pool has only
        # timelapses: show it first, keep the rest browsable.
        return [target, *default_pool], 0

    return selected, 0


def list_lif_series(
    path: str | Path,
    exclude_snapshots: bool = True,
    only_timelapse: bool = False,
    merge_pb_series: bool = True,
) -> list[LifSeriesMetadata]:
    """Print a summary table of the series in a `.lif` file and return them."""
    path = Path(path)
    series_list = parse_lif_metadata(
        path,
        exclude_snapshots=exclude_snapshots,
        only_timelapse=only_timelapse,
        merge_pb_series=merge_pb_series,
    )
    print(f"\n=== {path.name} ({len(series_list)} series) ===")
    print(
        f"{'Idx':>6} | {'Name':<30} | {'Shape (T,C,Y,X)':<17} | "
        f"{'Dur [s]':>7} | {'Pixel [µm]':<10} | {'Pre':>3} | Laser ROIs"
    )
    print("-" * 104)
    for s in series_list:
        shape = f"({s.size_t},{s.size_c},{s.size_y},{s.size_x})"
        duration = f"{s.total_duration_s:.1f}" if s.total_duration_s else "-"
        pixel = f"{s.pixel_size_um:.4f}" if s.pixel_size_um else "N/A"
        rois = (
            ", ".join(
                f"{c.name}({c.x_px:.0f},{c.y_px:.0f})" for c in s.laser_coordinates
            )
            or "-"
        )
        print(
            f"{s.index_label:>6} | {s.full_path:<30} | {shape:<17} | "
            f"{duration:>7} | {pixel:<10} | {s.pre_bleach_frames:>3} | {rois}"
        )
    return series_list


# Physical scale


@dataclass(frozen=True)
class _DisplayScale:
    """How to map pixel coordinates to displayed coordinates (nm or px)."""

    y_nm: float
    x_nm: float
    is_physical: bool

    @classmethod
    def for_series(cls, meta: LifSeriesMetadata) -> _DisplayScale:
        if not (meta.pixel_size_x_um or meta.pixel_size_y_um):
            return cls(1.0, 1.0, is_physical=False)
        # If only one axis is calibrated, assume square pixels.
        y_um = meta.pixel_size_y_um or meta.pixel_size_x_um or 1.0
        x_um = meta.pixel_size_x_um or meta.pixel_size_y_um or 1.0
        return cls(y_um * 1000.0, x_um * 1000.0, is_physical=True)

    @property
    def unit(self) -> str:
        return "nm" if self.is_physical else "px"

    def roi_radius_display(self, radius_um: float) -> float:
        """ROI radius in display units.

        Without calibration the value is used as a radius in pixels, so the
        circle is at least drawn somewhere sensible.
        """
        return radius_um * 1000.0 if self.is_physical else radius_um

    def roi_radius_px(self, radius_um: float) -> tuple[float, float]:
        """ROI radius as `(ry, rx)` in pixels."""
        radius = self.roi_radius_display(radius_um)
        return radius / self.y_nm, radius / self.x_nm

    def napari_kwargs(self, with_time_axis: bool) -> dict[str, Any]:
        """`scale`/`units` arguments for Napari layers (T axis left unscaled)."""
        scale: tuple[float, ...] = (self.y_nm, self.x_nm)
        units: tuple[str, ...] = ("nm", "nm")
        if with_time_axis:
            scale = (1.0, *scale)
            units = ("s", *units)
        if not self.is_physical:
            return {"scale": scale}
        return {"scale": scale, "units": units}

    def mpl_extent(self, size_x: int, size_y: int) -> tuple[float, ...] | None:
        """`imshow` extent (left, right, bottom, top) in nm, or None for pixels."""
        if not self.is_physical:
            return None
        return (0.0, size_x * self.x_nm, size_y * self.y_nm, 0.0)


# Napari


def _add_segmentation_layers(
    viewer: Any,
    seg: SegmentationResult,
    meta: LifSeriesMetadata,
    nuclei_visible: bool = True,
    endo_visible: bool = True,
    bg_visible: bool = False,
) -> dict[str, Any]:
    """Overlay Stage 2 nuclear, endogenous-foci, and background masks in Napari."""
    scale_kwargs = _DisplayScale.for_series(meta).napari_kwargs(with_time_axis=False)
    layers: dict[str, Any] = {"nuclei": None, "endo": None, "bg": None}

    layers["nuclei"] = viewer.add_labels(
        seg.nuclei_labels,
        name=f"Nuclei Labels (n={seg.n_nuclei})",
        opacity=0.35,
        visible=nuclei_visible,
        **scale_kwargs,
    )

    if np.any(seg.endogenous_mask):
        layers["endo"] = viewer.add_labels(
            seg.endogenous_mask.astype(np.uint8) * 3,
            name=f"Endogenous Foci t_pre ({int(seg.endogenous_mask.sum())} px)",
            opacity=0.65,
            visible=endo_visible,
            **scale_kwargs,
        )

    layers["bg"] = viewer.add_labels(
        seg.background_mask.astype(np.uint8) * 2,
        name=f"Background Mask ({seg.background_mask.mean() * 100:.0f}%)",
        opacity=0.25,
        visible=bg_visible,
        **scale_kwargs,
    )
    return layers


def _import_napari() -> Any:
    try:
        return importlib.import_module("napari")
    except ImportError as exc:
        raise ImportError(
            "Napari is not installed in the current environment. "
            'Install it via `pip install "napari[all]"` or use '
            "`view_lif_series(..., backend='matplotlib')`."
        ) from exc


def _setup_napari_overlays(viewer: Any, font_size: int = 10) -> None:
    viewer.scale_bar.visible = True
    viewer.scale_bar.box = True
    viewer.text_overlay.visible = True
    viewer.text_overlay.position = "top_left"
    viewer.text_overlay.color = "white"
    viewer.text_overlay.font_size = font_size


def _add_laser_points(
    viewer: Any,
    meta: LifSeriesMetadata,
    scale: _DisplayScale,
    name: str,
    visible: bool = True,
    show_durations: bool = False,
) -> Any:
    """Add a Points layer with a cross at every laser target (may be empty)."""
    points = meta.laser_coordinates
    kwargs: dict[str, Any] = {
        "name": name,
        "symbol": "cross",
        "size": 14,
        "face_color": LASER_COLOR,
        "border_color": LASER_COLOR,
        "visible": visible,
        **scale.napari_kwargs(with_time_axis=False),
    }
    if points:
        labels = [
            f"{p.name} ({p.duration_ms:.0f} ms)"
            if show_durations and p.duration_ms
            else p.name
            for p in points
        ]
        kwargs["text"] = {
            "string": labels,
            "color": LASER_COLOR,
            "translation": _LABEL_OFFSET,
        }
    coords_yx = np.array([[p.y_px, p.x_px] for p in points], dtype=float).reshape(-1, 2)
    return viewer.add_points(coords_yx, **kwargs)


def _add_roi_circles(
    viewer: Any,
    meta: LifSeriesMetadata,
    scale: _DisplayScale,
    radius_um: float,
    name: str,
    visible: bool = True,
) -> Any:
    """Add a Shapes layer with the measurement circle around every laser target."""
    ry_px, rx_px = scale.roi_radius_px(radius_um)
    # Napari ellipses are given as [[center_y, center_x], [radius_y, radius_x]].
    ellipses = [
        np.array([[p.y_px, p.x_px], [ry_px, rx_px]]) for p in meta.laser_coordinates
    ]
    return viewer.add_shapes(
        ellipses,
        shape_type="ellipse",
        name=name,
        edge_color=LASER_COLOR,
        face_color="transparent",
        edge_width=1.5,
        visible=visible,
        **scale.napari_kwargs(with_time_axis=False),
    )


@dataclass
class _SeriesLayers:
    channels: list[Any] = field(default_factory=list)
    laser: Any = None
    roi: Any = None


def _add_series_layers(
    viewer: Any,
    frames: np.ndarray,
    meta: LifSeriesMetadata,
    roi_radius_um: float = 1.0,
    channel_names: Sequence[str] = DEFAULT_CHANNEL_NAMES,
    channel_colormaps: Sequence[str] = DEFAULT_CHANNEL_COLORMAPS,
    channel_visible: Sequence[bool] | None = None,
    laser_visible: bool = True,
    roi_visible: bool = True,
) -> _SeriesLayers:
    """Add image, laser target and ROI layers for one `(T, C, Y, X)` series."""
    scale = _DisplayScale.for_series(meta)
    layers = _SeriesLayers()

    for c in range(frames.shape[1]):
        is_visible = (
            channel_visible[c]
            if channel_visible is not None and c < len(channel_visible)
            else True
        )
        layer = viewer.add_image(
            frames[:, c, :, :],
            name=channel_names[c] if c < len(channel_names) else f"Channel {c}",
            colormap=channel_colormaps[c] if c < len(channel_colormaps) else "gray",
            # Extra channels are added on top of the first one.
            blending="translucent" if c == 0 else "additive",
            visible=is_visible,
            **scale.napari_kwargs(with_time_axis=True),
        )
        layers.channels.append(layer)

    if not meta.laser_coordinates:
        return layers

    layers.laser = _add_laser_points(
        viewer,
        meta,
        scale,
        name="Laser target (+)",
        visible=laser_visible,
        show_durations=True,
    )
    if roi_radius_um > 0:
        _, rx_px = scale.roi_radius_px(roi_radius_um)
        if scale.is_physical:
            roi_name = f"ROI (r={roi_radius_um * 1000:.0f} nm / {rx_px:.1f} px)"
        else:
            roi_name = f"ROI (r={roi_radius_um:g} px)"
        layers.roi = _add_roi_circles(
            viewer, meta, scale, roi_radius_um, name=roi_name, visible=roi_visible
        )
    return layers


def view_in_napari(
    frames: np.ndarray,
    meta: LifSeriesMetadata,
    roi_radius_um: float = 1.0,
    channel_names: Sequence[str] = DEFAULT_CHANNEL_NAMES,
    channel_colormaps: Sequence[str] = DEFAULT_CHANNEL_COLORMAPS,
    run: bool = True,
) -> Any:
    """Show one already loaded `(T, C, Y, X)` series in Napari."""
    napari = _import_napari()
    viewer = napari.Viewer(
        title=(
            f"FociPy — [{meta.index_label}] {meta.full_path} "
            f"({_pixel_size_label(meta)}, pre={meta.pre_bleach_frames})"
        )
    )
    _add_series_layers(
        viewer,
        frames,
        meta,
        roi_radius_um=roi_radius_um,
        channel_names=channel_names,
        channel_colormaps=channel_colormaps,
    )
    _setup_napari_overlays(viewer)

    def update_status(_event: Any = None) -> None:
        frame = int(viewer.dims.current_step[0])
        viewer.text_overlay.text = _format_hud_text(meta, frame)
        viewer.status = _frame_status_summary(meta, frame)

    viewer.dims.events.current_step.connect(update_status)
    update_status()

    if run:
        napari.run()
    return viewer


@dataclass
class _Thumbnail:
    """Downsampled preview of one series, used by the Napari gallery."""

    size: int
    # One normalized (size, size) float32 image per channel, values in [0, 1].
    channels: list[np.ndarray]
    # Laser target positions in thumbnail pixel coordinates.
    laser_xy: list[tuple[float, float]]


def _fit_thumbnail_channel(
    image: np.ndarray, size: int = 96
) -> tuple[np.ndarray, float, int, int]:
    """Letterbox a 2D image into a `(size, size)` canvas normalized to [0, 1].

    Returns `(canvas, scale, offset_x, offset_y)` so that overlay coordinates
    can be mapped the same way: `thumb_x = offset_x + x * scale`.
    """
    from PIL import Image

    height, width = image.shape[:2]
    scale = min(size / max(width, 1), size / max(height, 1))
    new_w = max(1, round(width * scale))
    new_h = max(1, round(height * scale))
    resized = np.asarray(
        Image.fromarray(image).resize((new_w, new_h), Image.Resampling.BILINEAR),
        dtype=np.float32,
    )
    # Percentile stretch so a few hot pixels don't make the preview black.
    low = float(np.percentile(resized, 1))
    high = float(np.percentile(resized, 99.6))
    normalized = np.clip((resized - low) / max(high - low, 1e-6), 0.0, 1.0)

    canvas = np.zeros((size, size), dtype=np.float32)
    offset_y = (size - new_h) // 2
    offset_x = (size - new_w) // 2
    canvas[offset_y : offset_y + new_h, offset_x : offset_x + new_w] = normalized
    return canvas, scale, offset_x, offset_y


def _extract_series_thumbnails(
    path: str | Path,
    series_list: Sequence[LifSeriesMetadata],
    thumb_size: int = 96,
) -> list[_Thumbnail]:
    """Build one small preview per series by reading a single frame of each.

    Only one post-bleach frame per channel is read, so this stays cheap even
    for files of several gigabytes.
    """
    from readlif.reader import LifFile

    lif = LifFile(str(path))
    thumbnails: list[_Thumbnail] = []
    for meta in series_list:
        # Read from the first sub-series: it holds the pre-bleach frames and Pb1.
        first_index = (
            meta.sub_series_indices[0] if meta.sub_series_indices else meta.index
        )
        first_n_frames = (
            meta.sub_series_frame_counts[0]
            if meta.sub_series_frame_counts
            else meta.size_t
        )
        frame = min(
            meta.pre_bleach_frames + _THUMBNAIL_FRAMES_AFTER_BLEACH,
            max(0, first_n_frames - 1),
        )
        lif_image = lif.get_image(first_index)

        channels: list[np.ndarray] = []
        scale, offset_x, offset_y = 1.0, 0, 0
        for c in range(meta.size_c):
            plane = np.asarray(lif_image.get_frame(z=0, t=frame, c=c))
            canvas, scale, offset_x, offset_y = _fit_thumbnail_channel(
                plane, thumb_size
            )
            channels.append(canvas)

        laser_xy = [
            (offset_x + p.x_px * scale, offset_y + p.y_px * scale)
            for p in meta.laser_coordinates
        ]
        thumbnails.append(_Thumbnail(thumb_size, channels, laser_xy))
    return thumbnails


def _compose_thumbnail_rgb(
    thumbnail: _Thumbnail,
    visible_channels: Sequence[bool],
    channel_colormaps: Sequence[str],
    show_laser: bool = True,
) -> np.ndarray:
    """Blend the visible thumbnail channels into an `(H, W, 3)` uint8 image.

    Mirrors what the main viewer shows: same colormaps, additive blending,
    and the laser crosses only when the laser layer is visible.
    """
    import matplotlib

    size = thumbnail.size
    rgb = np.zeros((size, size, 3), dtype=np.float32)
    for c, channel in enumerate(thumbnail.channels):
        if c < len(visible_channels) and not visible_channels[c]:
            continue
        cmap_name = channel_colormaps[c] if c < len(channel_colormaps) else "gray"
        cmap = matplotlib.colormaps.get(cmap_name, matplotlib.colormaps["gray"])
        rgb = np.clip(rgb + cmap(channel)[..., :3], 0.0, 1.0)
    rgb_u8 = (rgb * 255.0).astype(np.uint8)

    if show_laser:
        # Draw a 9 px wide "+" at every target, clipped to the canvas.
        cross_color = (50, 255, 50)
        for x, y in thumbnail.laser_xy:
            if not (math.isfinite(x) and math.isfinite(y)):
                continue
            cx, cy = round(x), round(y)
            for d in range(-4, 5):
                if 0 <= cy < size and 0 <= cx + d < size:
                    rgb_u8[cy, cx + d] = cross_color
                if 0 <= cy + d < size and 0 <= cx < size:
                    rgb_u8[cy + d, cx] = cross_color
    return rgb_u8


@dataclass
class _BrowserState:
    """Mutable state shared by the callbacks of the Napari series browser."""

    position: int
    meta: LifSeriesMetadata
    # Display settings remembered across series, indexed by channel.
    channel_visible: list[bool]
    channel_colormaps: list[str]
    laser_visible: bool = True
    roi_visible: bool = True
    nuclei_visible: bool = True
    endo_visible: bool = True
    bg_visible: bool = False
    # True while layers are being replaced. Removing and adding layers fires
    # visibility/colormap events, which must not overwrite the user's settings.
    loading: bool = False
    gallery: Any = None
    counter_label: Any = None


def browse_lif_in_napari(
    path: str | Path,
    series_list: Sequence[LifSeriesMetadata],
    initial_idx: int = 0,
    roi_radius_um: float = 1.0,
    merge_pb_series: bool = True,
    channel_names: Sequence[str] = DEFAULT_CHANNEL_NAMES,
    channel_colormaps: Sequence[str] = DEFAULT_CHANNEL_COLORMAPS,
    thumb_size: int = 96,
    show_segmentation: bool = False,
    config: PipelineConfig | None = None,
    run: bool = True,
) -> Any:
    """Napari window that shows one series at a time, with a thumbnail gallery.

    Only the current series is kept in memory. Navigate by clicking a
    thumbnail, with the Prev/Next buttons, or with `[`/`p` and `]`/`n`.
    Channel visibility, colormaps and laser-layer visibility are kept when
    switching series and are mirrored in the thumbnails.
    """
    napari = _import_napari()
    path = Path(path)
    if not series_list:
        raise ValueError(f"No series to display from {path.name}")

    n_series = len(series_list)
    max_channels = max(m.size_c for m in series_list)
    start = max(0, min(initial_idx, n_series - 1))
    state = _BrowserState(
        position=start,
        meta=series_list[start],
        channel_visible=[True] * max_channels,
        channel_colormaps=[
            channel_colormaps[c] if c < len(channel_colormaps) else "gray"
            for c in range(max_channels)
        ],
    )

    viewer = napari.Viewer(title=f"FociPy — {path.name}")
    _setup_napari_overlays(viewer)
    thumbnails: list[_Thumbnail] = []

    def update_status(_event: Any = None) -> None:
        meta = state.meta
        frame = int(viewer.dims.current_step[0]) if viewer.dims.ndim >= 3 else 0
        viewer.text_overlay.text = _format_hud_text(meta, frame)
        viewer.status = (
            f"Series {state.position + 1}/{n_series} | "
            f"{_frame_status_summary(meta, frame)}"
        )

    viewer.dims.events.current_step.connect(update_status)

    def refresh_thumbnails() -> None:
        if state.gallery is None or not thumbnails:
            return
        from qtpy import QtGui

        for row, thumbnail in enumerate(thumbnails):
            item = state.gallery.item(row)
            if item is None:
                continue
            rgb = _compose_thumbnail_rgb(
                thumbnail,
                visible_channels=state.channel_visible,
                channel_colormaps=state.channel_colormaps,
                show_laser=state.laser_visible,
            )
            height, width, _ = rgb.shape
            # QImage does not copy the buffer it is given, so make a deep copy
            # before the temporary bytes object is released.
            image = QtGui.QImage(
                rgb.tobytes(),
                width,
                height,
                3 * width,
                QtGui.QImage.Format.Format_RGB888,
            ).copy()
            item.setIcon(QtGui.QIcon(QtGui.QPixmap.fromImage(image)))

    def on_layer_change(
        update: Callable[[], None], *, refresh_gallery: bool = True
    ) -> Callable[[Any], None]:
        """Wrap a state update into a Napari event handler."""

        def handler(_event: Any) -> None:
            if state.loading:
                return
            update()
            if refresh_gallery:
                refresh_thumbnails()

        return handler

    def watch_channel(channel: int, layer: Any) -> None:
        def store_visibility() -> None:
            state.channel_visible[channel] = bool(layer.visible)

        def store_colormap() -> None:
            state.channel_colormaps[channel] = str(layer.colormap.name)

        layer.events.visible.connect(on_layer_change(store_visibility))
        layer.events.colormap.connect(on_layer_change(store_colormap))

    def sync_layers_to_state(layers: _SeriesLayers) -> None:
        """Keep display settings in `state` in sync with the user's changes."""
        for channel, layer in enumerate(layers.channels):
            watch_channel(channel, layer)

        laser, roi = layers.laser, layers.roi
        if laser is not None:

            def store_laser_visibility() -> None:
                state.laser_visible = bool(laser.visible)

            laser.events.visible.connect(on_layer_change(store_laser_visibility))
        if roi is not None:

            def store_roi_visibility() -> None:
                state.roi_visible = bool(roi.visible)

            # ROI circles are not drawn on thumbnails, so skip gallery redraw.
            roi.events.visible.connect(
                on_layer_change(store_roi_visibility, refresh_gallery=False)
            )

    def show_series(position: int) -> None:
        if state.loading:
            return
        position %= n_series  # wrap around at both ends
        state.loading = True
        try:
            target = series_list[position]
            viewer.status = f"Loading [{target.index}] {target.full_path}..."
            frames, meta = load_lif_series(
                path, target.index, merge_pb_series=merge_pb_series
            )
            state.position = position
            state.meta = meta

            viewer.layers.clear()
            layers = _add_series_layers(
                viewer,
                frames,
                meta,
                roi_radius_um=roi_radius_um,
                channel_names=channel_names,
                channel_colormaps=state.channel_colormaps,
                channel_visible=state.channel_visible,
                laser_visible=state.laser_visible,
                roi_visible=state.roi_visible,
            )
            sync_layers_to_state(layers)

            if show_segmentation:
                cfg_seg = config if config is not None else PipelineConfig()
                preproc = preprocess_timelapse(frames, config=cfg_seg, meta=meta)
                seg = segment_series(
                    preproc,
                    config=cfg_seg,
                    laser_coordinates=meta.laser_coordinates,
                )
                seg_layers = _add_segmentation_layers(
                    viewer,
                    seg,
                    meta,
                    nuclei_visible=state.nuclei_visible,
                    endo_visible=state.endo_visible,
                    bg_visible=state.bg_visible,
                )
                for key, attr in (
                    ("nuclei", "nuclei_visible"),
                    ("endo", "endo_visible"),
                    ("bg", "bg_visible"),
                ):
                    seg_lyr = seg_layers.get(key)
                    if seg_lyr is not None:

                        def _store_seg_vis(
                            a: str = attr, lyr: Any = seg_lyr
                        ) -> None:
                            setattr(state, a, bool(lyr.visible))

                        seg_lyr.events.visible.connect(
                            on_layer_change(_store_seg_vis, refresh_gallery=False)
                        )

            viewer.title = (
                f"FociPy ({position + 1}/{n_series}) — [{meta.index_label}] "
                f"{meta.full_path} ({_pixel_size_label(meta)})"
            )
            if viewer.dims.ndim >= 3:
                viewer.dims.set_current_step(0, 0)
            viewer.reset_view()
            update_status()

            if state.gallery is not None:
                # Selecting the row programmatically must not trigger another load.
                state.gallery.blockSignals(True)
                state.gallery.setCurrentRow(position)
                item = state.gallery.item(position)
                if item is not None:
                    state.gallery.scrollToItem(item)
                state.gallery.blockSignals(False)
            if state.counter_label is not None:
                state.counter_label.setText(
                    f"Series {position + 1} / {n_series}   ({path.name})"
                )
        finally:
            state.loading = False

    if n_series > 1:
        thumbnails = _extract_series_thumbnails(path, series_list, thumb_size)
        panel = _build_gallery_panel(
            state,
            series_list,
            path,
            thumb_size,
            on_previous=lambda: show_series(state.position - 1),
            on_next=lambda: show_series(state.position + 1),
            on_select=show_series,
        )
        refresh_thumbnails()
        viewer.window.add_dock_widget(panel, name="Series Gallery", area="right")

        for key in ("[", "p"):
            viewer.bind_key(key, lambda _viewer: show_series(state.position - 1))
        for key in ("]", "n"):
            viewer.bind_key(key, lambda _viewer: show_series(state.position + 1))

    show_series(state.position)

    if run:
        napari.run()
    return viewer


def _build_gallery_panel(
    state: _BrowserState,
    series_list: Sequence[LifSeriesMetadata],
    path: Path,
    thumb_size: int,
    on_previous: Callable[[], None],
    on_next: Callable[[], None],
    on_select: Callable[[int], None],
) -> Any:
    """Create the dock widget with the counter, Prev/Next buttons and thumbnails.

    Stores the gallery list and the counter label in `state`.
    """
    from qtpy import QtCore, QtWidgets

    panel = QtWidgets.QWidget()
    layout = QtWidgets.QVBoxLayout(panel)
    layout.setContentsMargins(6, 6, 6, 6)

    counter_label = QtWidgets.QLabel(
        f"Series {state.position + 1} / {len(series_list)}   ({path.name})"
    )
    counter_label.setWordWrap(True)
    layout.addWidget(counter_label)

    buttons = QtWidgets.QHBoxLayout()
    prev_button = QtWidgets.QPushButton("◀ Prev ([)")
    next_button = QtWidgets.QPushButton("Next (]) ▶")
    prev_button.clicked.connect(on_previous)
    next_button.clicked.connect(on_next)
    buttons.addWidget(prev_button)
    buttons.addWidget(next_button)
    layout.addLayout(buttons)

    gallery = QtWidgets.QListWidget()
    gallery.setViewMode(QtWidgets.QListView.ViewMode.IconMode)
    gallery.setIconSize(QtCore.QSize(thumb_size, thumb_size))
    # Extra room under each icon for the two-line caption.
    gallery.setGridSize(QtCore.QSize(thumb_size + 28, thumb_size + 42))
    gallery.setResizeMode(QtWidgets.QListView.ResizeMode.Adjust)
    gallery.setMovement(QtWidgets.QListView.Movement.Static)
    gallery.setWrapping(True)
    gallery.setWordWrap(True)
    gallery.setSpacing(4)
    gallery.setMinimumWidth(thumb_size * 2 + 84)  # at least two columns

    for meta in series_list:
        item = QtWidgets.QListWidgetItem(_series_thumbnail_caption(meta))
        duration = f"{meta.total_duration_s:.1f} s" if meta.total_duration_s else "-"
        item.setToolTip(
            f"[{meta.index}] {meta.full_path}\n"
            f"Shape: {meta.size_t}×{meta.size_c}×{meta.size_y}×{meta.size_x} | "
            f"Scale: {_pixel_size_label(meta)} | Dur: {duration} | "
            f"ROIs: {meta.n_irradiated_cells}"
        )
        item.setTextAlignment(QtCore.Qt.AlignmentFlag.AlignHCenter)
        gallery.addItem(item)

    # Row is -1 when the selection is cleared.
    gallery.currentRowChanged.connect(lambda row: on_select(row) if row >= 0 else None)
    layout.addWidget(gallery, stretch=1)

    hint = QtWidgets.QLabel(
        "Thumbnails follow the visible layers and colormaps.\n"
        "Shortcuts: '[' / 'p' = previous, ']' / 'n' = next"
    )
    hint.setStyleSheet("color: gray; font-size: 11px;")
    layout.addWidget(hint)

    state.gallery = gallery
    state.counter_label = counter_label
    return panel


def view_grid_in_napari(
    path: str | Path,
    series_list: Sequence[LifSeriesMetadata],
    roi_radius_um: float = 1.0,
    merge_pb_series: bool = True,
    protein_channel: int = 0,
    run: bool = True,
) -> Any:
    """Show several series side by side using Napari's grid mode.

    Each tile holds the protein channel of one series plus its laser targets
    and ROI circles. All selected series are loaded into memory.
    """
    napari = _import_napari()
    path = Path(path)
    if not series_list:
        raise ValueError(f"No series to display from {path.name}")

    loaded = [
        load_lif_series(path, m.index, merge_pb_series=merge_pb_series)
        for m in series_list
    ]
    # Napari's grid puts `stride` consecutive layers into one tile, so every
    # series must add the same number of layers. Series without laser targets
    # get empty placeholder layers to keep the tiles aligned.
    any_targets = any(meta.laser_coordinates for _, meta in loaded)
    draw_rois = any_targets and roi_radius_um > 0
    layers_per_tile = 1 + int(any_targets) + int(draw_rois)

    viewer = napari.Viewer(title=f"FociPy Grid ({len(loaded)} series) — {path.name}")
    for frames, meta in loaded:
        scale = _DisplayScale.for_series(meta)
        channel = min(protein_channel, frames.shape[1] - 1)
        tag = f"[{meta.index_label}] {meta.parent_name or meta.name}"

        viewer.add_image(
            frames[:, channel, :, :],
            name=f"{tag} — Fluo",
            colormap=DEFAULT_CHANNEL_COLORMAPS[0],
            **scale.napari_kwargs(with_time_axis=True),
        )
        if any_targets:
            _add_laser_points(viewer, meta, scale, name=f"{tag} — Laser (+)")
        if draw_rois:
            _add_roi_circles(viewer, meta, scale, roi_radius_um, name=f"{tag} — ROI")

    viewer.grid.stride = layers_per_tile
    viewer.grid.spacing = 0.05
    viewer.grid.enabled = True

    _setup_napari_overlays(viewer, font_size=9)
    viewer.text_overlay.text = "\n".join(
        [
            f"Grid: {len(loaded)} series ({path.name})",
            *(
                f"  {i}. [{meta.index}] {meta.full_path} ({meta.size_t} fr)"
                for i, (_, meta) in enumerate(loaded, start=1)
            ),
        ]
    )

    if run:
        napari.run()
    return viewer


# Matplotlib


def _keep_widgets_alive(fig: Any, *widgets: Any) -> None:
    """Tie Matplotlib widgets to the figure's lifetime.

    The canvas only keeps weak references to widget methods, so a Slider or
    Button created inside a function is garbage-collected (and stops reacting)
    once that function returns. A plain closure registered on the canvas is
    stored strongly and keeps the widgets referenced.
    """
    fig.canvas.mpl_connect("close_event", lambda _event: widgets)


def _contrast_limits(stack: np.ndarray) -> tuple[float, float]:
    """Display range taken over the whole timelapse so brightness doesn't jump."""
    vmin = float(np.percentile(stack, 1))
    vmax = float(np.percentile(stack, 99.8))
    return vmin, max(vmax, vmin + 1.0)


def _draw_laser_targets(
    ax: Any,
    meta: LifSeriesMetadata,
    scale: _DisplayScale,
    roi_radius_um: float,
    marker_size: float = 12,
    show_labels: bool = True,
) -> None:
    from matplotlib.patches import Circle

    radius = scale.roi_radius_display(roi_radius_um)
    for point in meta.laser_coordinates:
        x = point.x_px * scale.x_nm
        y = point.y_px * scale.y_nm
        ax.plot(
            x,
            y,
            marker="+",
            color=LASER_COLOR,
            markersize=marker_size,
            markeredgewidth=1.5,
        )
        if roi_radius_um > 0:
            ax.add_patch(
                Circle(
                    (x, y),
                    radius=radius,
                    edgecolor=LASER_COLOR,
                    facecolor="none",
                    linestyle="--",
                    linewidth=1.2,
                )
            )
        if show_labels:
            ax.annotate(
                point.name,
                (x, y),
                xytext=(6, -6),
                textcoords="offset points",
                color=LASER_COLOR,
                fontsize=8,
                fontweight="bold",
            )


def _draw_channel(
    ax: Any,
    stack: np.ndarray,
    meta: LifSeriesMetadata,
    roi_radius_um: float,
    cmap: str,
    marker_size: float = 12,
    show_labels: bool = True,
) -> Any:
    """Draw frame 0 of a `(T, Y, X)` stack with laser overlays; return the image."""
    scale = _DisplayScale.for_series(meta)
    vmin, vmax = _contrast_limits(stack)
    image = ax.imshow(
        stack[0],
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        extent=scale.mpl_extent(stack.shape[2], stack.shape[1]),
    )
    ax.set_xlabel(f"X [{scale.unit}]", fontsize=8)
    ax.set_ylabel(f"Y [{scale.unit}]", fontsize=8)
    _draw_laser_targets(ax, meta, scale, roi_radius_um, marker_size, show_labels)
    return image


def _add_frame_slider(
    fig: Any, rect: tuple[float, float, float, float], n_frames: int
) -> Any:
    from matplotlib.widgets import Slider

    return Slider(
        ax=fig.add_axes(rect),
        label="Frame (T)",
        valmin=0,
        valmax=max(1, n_frames - 1),
        valinit=0,
        valstep=1,
    )


def _series_title(meta: LifSeriesMetadata, frame: int, prefix: str = "") -> str:
    return (
        f"{prefix}[{meta.index_label}] {meta.full_path} | "
        f"{_frame_status_summary(meta, frame)} | {_pixel_size_label(meta)}"
    )


def view_in_matplotlib(
    frames: np.ndarray,
    meta: LifSeriesMetadata,
    roi_radius_um: float = 1.0,
    show: bool = True,
) -> Any:
    """Matplotlib timelapse viewer: one panel per channel and a frame slider."""
    import matplotlib.pyplot as plt

    n_frames, n_channels = frames.shape[:2]
    fig, axes = plt.subplots(1, n_channels, figsize=(6 * n_channels, 6), squeeze=False)
    fig.subplots_adjust(bottom=0.18, top=0.88)

    images = []
    for c in range(n_channels):
        ax = axes[0, c]
        images.append(
            _draw_channel(
                ax,
                frames[:, c],
                meta,
                roi_radius_um,
                _MPL_COLORMAPS[c % len(_MPL_COLORMAPS)],
            )
        )
        ax.set_title(f"Channel {c}")
    fig.suptitle(_series_title(meta, 0), fontsize=11, fontweight="bold")

    if n_frames > 1:
        slider = _add_frame_slider(fig, (0.15, 0.05, 0.7, 0.04), n_frames)

        def on_frame_change(value: float) -> None:
            frame = int(value)
            for c, image in enumerate(images):
                image.set_data(frames[frame, c])
            fig.suptitle(_series_title(meta, frame), fontsize=11, fontweight="bold")
            fig.canvas.draw_idle()

        slider.on_changed(on_frame_change)
        _keep_widgets_alive(fig, slider)

    if show:
        plt.show()
    return fig


@dataclass
class _MplBrowserState:
    position: int
    frames: np.ndarray
    meta: LifSeriesMetadata
    images: list[Any] = field(default_factory=list)


def browse_lif_in_matplotlib(
    path: str | Path,
    series_list: Sequence[LifSeriesMetadata],
    initial_idx: int = 0,
    roi_radius_um: float = 1.0,
    merge_pb_series: bool = True,
    show: bool = True,
) -> Any:
    """Matplotlib series browser with a frame slider and Prev/Next buttons."""
    import matplotlib.pyplot as plt
    from matplotlib.widgets import Button

    path = Path(path)
    if not series_list:
        raise ValueError(f"No series to display from {path.name}")
    if len(series_list) == 1:
        frames, meta = load_lif_series(
            path, series_list[0].index, merge_pb_series=merge_pb_series
        )
        return view_in_matplotlib(frames, meta, roi_radius_um=roi_radius_um, show=show)

    n_series = len(series_list)
    start = max(0, min(initial_idx, n_series - 1))
    frames, meta = load_lif_series(
        path, series_list[start].index, merge_pb_series=merge_pb_series
    )
    state = _MplBrowserState(start, frames, meta)

    # Size the figure for the widest channel count across the browsed series;
    # unused panels are hidden when viewing series with fewer channels.
    n_panels = max(m.size_c for m in series_list)
    fig, axes = plt.subplots(1, n_panels, figsize=(6 * n_panels, 6.2), squeeze=False)
    fig.subplots_adjust(bottom=0.22, top=0.88)

    slider = _add_frame_slider(fig, (0.18, 0.11, 0.64, 0.035), frames.shape[0])
    prev_button = Button(fig.add_axes((0.25, 0.03, 0.2, 0.05)), "◀ Prev Series")
    next_button = Button(fig.add_axes((0.55, 0.03, 0.2, 0.05)), "Next Series ▶")

    def title(frame: int) -> str:
        return _series_title(
            state.meta, frame, prefix=f"Series {state.position + 1}/{n_series}: "
        )

    def render_current_series() -> None:
        state.images = []
        n_frames, n_channels = state.frames.shape[:2]
        for c in range(n_panels):
            ax = axes[0, c]
            ax.clear()
            if c >= n_channels:
                ax.axis("off")
                continue
            cmap = _MPL_COLORMAPS[c % len(_MPL_COLORMAPS)]
            state.images.append(
                _draw_channel(ax, state.frames[:, c], state.meta, roi_radius_um, cmap)
            )
            ax.set_title(f"Channel {c}")

        slider.valmax = max(1, n_frames - 1)
        slider.ax.set_xlim(0, slider.valmax)
        slider.set_val(0)  # also redraws the title via on_frame_change
        fig.canvas.draw_idle()

    def show_series(position: int) -> None:
        position %= n_series  # wrap around at both ends
        state.frames, state.meta = load_lif_series(
            path, series_list[position].index, merge_pb_series=merge_pb_series
        )
        state.position = position
        render_current_series()

    def on_frame_change(value: float) -> None:
        frame = min(int(value), state.frames.shape[0] - 1)
        for c, image in enumerate(state.images):
            image.set_data(state.frames[frame, c])
        fig.suptitle(title(frame), fontsize=10, fontweight="bold")
        fig.canvas.draw_idle()

    slider.on_changed(on_frame_change)
    prev_button.on_clicked(lambda _event: show_series(state.position - 1))
    next_button.on_clicked(lambda _event: show_series(state.position + 1))
    _keep_widgets_alive(fig, slider, prev_button, next_button)

    render_current_series()
    if show:
        plt.show()
    return fig


def view_grid_in_matplotlib(
    path: str | Path,
    series_list: Sequence[LifSeriesMetadata],
    roi_radius_um: float = 1.0,
    merge_pb_series: bool = True,
    protein_channel: int = 0,
    show: bool = True,
) -> Any:
    """Show several series side by side (at most 3 columns) with one shared slider."""
    import matplotlib.pyplot as plt

    path = Path(path)
    if not series_list:
        raise ValueError(f"No series to display from {path.name}")
    loaded = [
        load_lif_series(path, m.index, merge_pb_series=merge_pb_series)
        for m in series_list
    ]
    n_series = len(loaded)
    n_cols = min(3, max(1, math.ceil(math.sqrt(n_series))))
    n_rows = math.ceil(n_series / n_cols)
    fig, axes = plt.subplots(
        n_rows, n_cols, figsize=(4.8 * n_cols, 4.8 * n_rows), squeeze=False
    )
    fig.subplots_adjust(bottom=0.14, top=0.90, hspace=0.32, wspace=0.25)

    tiles: list[tuple[Any, np.ndarray]] = []  # (image artist, (T, Y, X) stack)
    for i, (frames, meta) in enumerate(loaded):
        ax = axes.flat[i]
        stack = frames[:, min(protein_channel, frames.shape[1] - 1)]
        image = _draw_channel(
            ax, stack, meta, roi_radius_um, "magma", marker_size=10, show_labels=False
        )
        ax.set_title(f"[{meta.index}] {meta.parent_name or meta.name}", fontsize=9)
        tiles.append((image, stack))
    for ax in axes.flat[n_series:]:
        ax.axis("off")

    max_frames = max((stack.shape[0] for _, stack in tiles), default=1)

    def title(frame: int) -> str:
        return (
            f"FociPy Grid ({n_series} series) — {path.name} | "
            f"Frame {frame + 1}/{max_frames}"
        )

    fig.suptitle(title(0), fontsize=11, fontweight="bold")

    if max_frames > 1:
        slider = _add_frame_slider(fig, (0.18, 0.04, 0.64, 0.035), max_frames)

        def on_frame_change(value: float) -> None:
            frame = int(value)
            for image, stack in tiles:
                # Shorter series stay on their last frame.
                image.set_data(stack[min(frame, stack.shape[0] - 1)])
            fig.suptitle(title(frame), fontsize=11, fontweight="bold")
            fig.canvas.draw_idle()

        slider.on_changed(on_frame_change)
        _keep_widgets_alive(fig, slider)

    if show:
        plt.show()
    return fig


# Entry point


def view_lif_series(
    path: str | Path,
    series: int | str | Sequence[int | str] | None = None,
    roi_radius_um: float = 1.0,
    backend: str = "auto",
    merge_pb_series: bool = True,
    grid: bool = False,
    include_static: bool = False,
    protein_channel: int = 0,
    show_segmentation: bool = False,
    config: PipelineConfig | None = None,
) -> Any:
    """Load and display one or more series from a `.lif` file.

    Args:
        path: Path to the `.lif` file.
        series: Index or name, a list of them (or a comma-separated string),
            or `None` to browse all timelapse series in the file.
        roi_radius_um: Radius of the ROI circle drawn around each laser target.
        backend: `"napari"`, `"matplotlib"`, or `"auto"` (Napari if installed).
        merge_pb_series: Join `FRAP Series` with its `Pb2`/`Pb3` siblings.
        grid: Show the selected series side by side instead of the browser.
        include_static: Also browse single-frame images (`T = 1`).
        protein_channel: Channel shown in grid mode.
    """
    if backend not in {"auto", "napari", "matplotlib"}:
        raise ValueError(
            f"Unknown backend '{backend}'. Choose 'auto', 'napari', or 'matplotlib'."
        )

    path = Path(path)
    selected, start = resolve_lif_series(
        path,
        series=series,
        include_static=include_static,
        merge_pb_series=merge_pb_series,
        keep_all_for_browser=not grid,
    )

    if grid and series is None and len(selected) > DEFAULT_GRID_LIMIT:
        logger.warning(
            "Grid mode: showing the first %d of %d series (use -s to choose).",
            DEFAULT_GRID_LIMIT,
            len(selected),
        )
        selected = selected[:DEFAULT_GRID_LIMIT]

    use_napari = backend == "napari" or (
        backend == "auto" and importlib.util.find_spec("napari") is not None
    )
    if not use_napari:
        logger.info("Using the Matplotlib viewer.")

    if grid:
        grid_viewer = view_grid_in_napari if use_napari else view_grid_in_matplotlib
        return grid_viewer(
            path,
            selected,
            roi_radius_um=roi_radius_um,
            merge_pb_series=merge_pb_series,
            protein_channel=protein_channel,
        )

    if use_napari:
        return browse_lif_in_napari(
            path,
            selected,
            initial_idx=start,
            roi_radius_um=roi_radius_um,
            merge_pb_series=merge_pb_series,
            show_segmentation=show_segmentation,
            config=config,
        )
    return browse_lif_in_matplotlib(
        path,
        selected,
        initial_idx=start,
        roi_radius_um=roi_radius_um,
        merge_pb_series=merge_pb_series,
    )

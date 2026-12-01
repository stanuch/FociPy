"""Unit and integration tests for series selection and visualization utilities."""

from pathlib import Path

import matplotlib
import numpy as np
import pytest

from focipy.io_utils import LaserCoordinate, LifSeriesMetadata
from focipy.visualization import (
    _compose_thumbnail_rgb,
    _DisplayScale,
    _extract_series_thumbnails,
    _fit_thumbnail_channel,
    _parse_series_selectors,
    _phase_label,
    _Thumbnail,
    browse_lif_in_matplotlib,
    resolve_lif_series,
    view_grid_in_matplotlib,
    view_in_matplotlib,
)

matplotlib.use("Agg")

RAW_12UJ_PATH = Path(
    "data/raw/XRCC1/2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif"
)


def _sample_metadata(*, is_frap: bool = True) -> LifSeriesMetadata:
    return LifSeriesMetadata(
        index=3,
        name="FRAP Series02" if is_frap else "Series01",
        full_path="cell01/FRAP Series02" if is_frap else "cell01/Series01",
        parent_name="cell01",
        size_x=64,
        size_y=64,
        size_z=1,
        size_t=6 if is_frap else 1,
        size_c=2,
        pixel_size_x_um=0.06,
        pixel_size_y_um=0.06,
        frame_times_s=[0.0, 1.0, 2.0, 3.0, 13.0, 23.0] if is_frap else [],
        pre_bleach_frames=2 if is_frap else 0,
        laser_coordinates=(
            [LaserCoordinate("ROI1", x_px=32.0, y_px=32.0, x_m=0.0, y_m=0.0)]
            if is_frap
            else []
        ),
        sub_series_indices=[3, 4] if is_frap else [3],
        sub_series_names=["FRAP Series02", "FRAP Pb2 Series03"]
        if is_frap
        else ["Series01"],
        sub_series_frame_counts=[4, 2] if is_frap else [1],
    )


def test_parse_series_selectors() -> None:
    assert _parse_series_selectors(None) == []
    assert _parse_series_selectors(3) == [3]
    assert _parse_series_selectors("3, 9, 12uJ_05") == [3, 9, "12uJ_05"]
    assert _parse_series_selectors(["3", "9,14", "name"]) == [3, 9, 14, "name"]


def test_phase_labels_and_display_scale() -> None:
    frap_meta = _sample_metadata(is_frap=True)
    assert _phase_label(frap_meta, 0) == "PRE-BLEACH"
    assert _phase_label(frap_meta, 1) == "PRE-BLEACH"
    assert _phase_label(frap_meta, 2) == "POST-BLEACH (Pb1)"
    assert _phase_label(frap_meta, 4) == "POST-BLEACH (Pb2)"

    static_meta = _sample_metadata(is_frap=False)
    assert _phase_label(static_meta, 0) == ""

    scale = _DisplayScale.for_series(frap_meta)
    assert scale.is_physical is True
    assert scale.unit == "nm"
    assert scale.roi_radius_px(1.2) == pytest.approx((20.0, 20.0))


def test_thumbnail_letterbox_and_compositing_synthetic() -> None:
    # Rectangular 32x64 image -> letterboxed vertically into a 64x64 canvas.
    img = np.linspace(0, 255, 32 * 64, dtype=np.float32).reshape(32, 64)
    canvas, scale, off_x, off_y = _fit_thumbnail_channel(img, size=64)
    assert canvas.shape == (64, 64)
    assert scale == pytest.approx(1.0)
    assert (off_x, off_y) == (0, 16)

    thumb = _Thumbnail(
        size=64,
        channels=[canvas, np.full((64, 64), 0.5, dtype=np.float32)],
        laser_xy=[(32.0, 32.0), (float("nan"), 10.0)],
    )
    rgb = _compose_thumbnail_rgb(
        thumb, [True, True], ["magma", "gray"], show_laser=True
    )
    assert rgb.shape == (64, 64, 3)
    assert rgb.dtype == np.uint8
    # Green crosshair center should be drawn at (32, 32); NaN target is ignored.
    assert tuple(rgb[32, 32]) == (50, 255, 50)

    rgb_hidden = _compose_thumbnail_rgb(
        thumb, [False, False], ["magma", "gray"], show_laser=False
    )
    assert np.all(rgb_hidden == 0)


def test_view_in_matplotlib_synthetic_headless() -> None:
    import matplotlib.pyplot as plt

    meta = _sample_metadata(is_frap=True)
    frames = np.zeros((6, 2, 64, 64), dtype=np.uint8)
    frames[:, 0, 28:36, 28:36] = 180

    fig = view_in_matplotlib(frames, meta, roi_radius_um=1.0, show=False)
    assert fig is not None
    plt.close(fig)


@pytest.mark.skipif(
    not RAW_12UJ_PATH.exists(),
    reason="Integration test skipped: missing raw .lif file in data/raw/",
)
def test_resolve_lif_series_modes() -> None:
    # None -> all timelapse series in file.
    all_tl, start_idx = resolve_lif_series(RAW_12UJ_PATH)
    assert len(all_tl) >= 15
    assert start_idx == 0

    # Single selector in browser mode keeps the full pool and starts on target.
    pool, pos = resolve_lif_series(RAW_12UJ_PATH, series="9", keep_all_for_browser=True)
    assert len(pool) == len(all_tl)
    assert pool[pos].index == 9
    assert pool[pos].parent_name == "12uJ_03"

    # Multiple selectors (list or CSV) return a deduplicated subset in order.
    subset_list, idx1 = resolve_lif_series(
        RAW_12UJ_PATH, series=["3", "9", "14", "9"], keep_all_for_browser=False
    )
    subset_csv, idx2 = resolve_lif_series(
        RAW_12UJ_PATH, series="3,9,14", keep_all_for_browser=False
    )
    assert idx1 == 0 and idx2 == 0
    assert [m.index for m in subset_list] == [3, 9, 14]
    assert [m.index for m in subset_csv] == [3, 9, 14]


@pytest.mark.skipif(
    not RAW_12UJ_PATH.exists(),
    reason="Integration test skipped: missing raw .lif file in data/raw/",
)
def test_matplotlib_browser_and_grid_headless() -> None:
    import matplotlib.pyplot as plt

    subset, _ = resolve_lif_series(
        RAW_12UJ_PATH, series=["3", "9", "14"], keep_all_for_browser=False
    )

    fig_browser = browse_lif_in_matplotlib(
        RAW_12UJ_PATH, subset, initial_idx=0, roi_radius_um=1.0, show=False
    )
    assert fig_browser is not None
    plt.close(fig_browser)

    fig_grid = view_grid_in_matplotlib(
        RAW_12UJ_PATH, subset, roi_radius_um=1.0, show=False
    )
    assert fig_grid is not None
    plt.close(fig_grid)


@pytest.mark.skipif(
    not RAW_12UJ_PATH.exists(),
    reason="Integration test skipped: missing raw .lif file in data/raw/",
)
def test_thumbnail_extraction_and_channel_sync() -> None:
    subset, _ = resolve_lif_series(
        RAW_12UJ_PATH, series=["3", "9"], keep_all_for_browser=False
    )
    thumbs = _extract_series_thumbnails(RAW_12UJ_PATH, subset, thumb_size=96)
    assert len(thumbs) == 2
    assert len(thumbs[0].channels) == 2
    assert thumbs[0].channels[0].shape == (96, 96)

    rgb_both = _compose_thumbnail_rgb(
        thumbs[0], [True, True], ["magma", "gray"], show_laser=True
    )
    rgb_fluo_only = _compose_thumbnail_rgb(
        thumbs[0], [True, False], ["magma", "gray"], show_laser=False
    )
    rgb_trans_only = _compose_thumbnail_rgb(
        thumbs[0], [False, True], ["magma", "gray"], show_laser=False
    )
    rgb_none = _compose_thumbnail_rgb(
        thumbs[0], [False, False], ["magma", "gray"], show_laser=False
    )

    assert rgb_both.shape == (96, 96, 3)
    assert rgb_both.dtype == np.uint8
    assert not np.array_equal(rgb_both, rgb_fluo_only)
    assert not np.array_equal(rgb_fluo_only, rgb_trans_only)
    assert np.all(rgb_none == 0)

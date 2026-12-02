"""Unit and integration tests for FociPy Stage 2 segmentation."""

from pathlib import Path

import numpy as np
import pytest

from focipy.config import PipelineConfig
from focipy.io_utils import LaserCoordinate, load_lif_series
from focipy.preprocessing import preprocess_timelapse
from focipy.segmentation import segment_series

RAW_12UJ_PATH = Path(
    "data/raw/XRCC1/2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif"
)
RAW_53BP1_PATH = Path(
    "data/raw/53BP1/2026-05-06/2026-05-06_HeLa_mCherry-53BP1_488nm_FRAP-2s.lif"
)


def _make_synthetic_cell_scene() -> tuple[np.ndarray, list[LaserCoordinate]]:
    """Build a synthetic 2-nucleus scene with a dark nucleolus and 53BP1-NB spot."""
    ny, nx = 256, 256
    yy, xx = np.ogrid[:ny, :nx]
    stack = np.full((4, 2, ny, nx), 5, dtype=np.uint8)

    # Nucleus 1 (irradiated): radius 55 px (~9500 px² = 95 µm² at 0.1 µm/px)
    nuc1 = (xx - 85) ** 2 + (yy - 128) ** 2 <= 55**2
    # Dark nucleolus inside Nucleus 1 (must be filled by binary_fill_holes!)
    nucleolus1 = (xx - 75) ** 2 + (yy - 120) ** 2 <= 10**2
    # Pre-existing bright endogenous 53BP1-NB spot inside Nucleus 1 (radius 4 px)
    endo_spot = (xx - 105) ** 2 + (yy - 140) ** 2 <= 4**2

    # Nucleus 2 (control, un-irradiated, slightly touching Nucleus 1 at edge!)
    nuc2 = (xx - 185) ** 2 + (yy - 128) ** 2 <= 48**2

    for t in range(4):
        frame = np.full((ny, nx), 5, dtype=np.uint8)
        frame[nuc1] = 45
        frame[nucleolus1] = 6  # dark hole inside nucleus
        frame[endo_spot] = 220  # bright pre-existing 53BP1-NB
        frame[nuc2] = 65  # higher expression control cell
        stack[t, 0] = frame
        stack[t, 1] = 120

    rois = [
        LaserCoordinate(name="ROI1", x_px=90.0, y_px=128.0, x_m=0.0, y_m=0.0),
        LaserCoordinate(name="ROI2_miss", x_px=15.0, y_px=15.0, x_m=0.0, y_m=0.0),
    ]
    return stack, rois


def test_segment_synthetic_nuclei_endogenous_and_background() -> None:
    """Verify Watershed separation, nucleolus filling, endo masking, and bg buffer."""
    frames, rois = _make_synthetic_cell_scene()
    cfg = PipelineConfig()
    cfg.segmentation.min_nucleus_area_um2 = 30.0
    cfg.segmentation.max_nucleus_area_um2 = 400.0
    cfg.segmentation.min_nucleus_distance_um = 4.0
    cfg.segmentation.bg_dilation_um = 1.5

    preproc = preprocess_timelapse(frames, config=cfg, pixel_size_um=0.1)
    seg = segment_series(preproc, config=cfg, laser_coordinates=rois)

    # 1. Both nuclei segmented cleanly into 2 separate labels
    assert seg.n_nuclei == 2
    assert len(seg.irradiated_nucleus_ids) == 1
    assert len(seg.control_nucleus_ids) == 1

    # 2. Dark nucleolus at (x=75, y=120) was filled inside Nucleus 1
    assert seg.nuclei_labels[120, 75] > 0

    # 3. Pre-existing endogenous focus at (x=105, y=140) detected, while brighter
    #    uniform control cell Nucleus 2 was NOT falsely flagged as endogenous!
    assert seg.endogenous_mask[140, 105]
    assert not seg.endogenous_mask[128, 185]

    # 4. ROI1 assigned to Nucleus 1; ROI2_miss flagged outside_nucleus
    a1, a2 = seg.roi_assignments
    assert a1.nucleus_id is not None and not a1.qc_outside_nucleus
    assert a2.nucleus_id is None and a2.qc_outside_nucleus

    # 5. Background mask excludes nuclei AND a 15 px (1.5 µm) halo around them
    assert not np.any(seg.background_mask & (seg.nuclei_labels > 0))
    # Point 5 px outside Nucleus 1 boundary (85 - 55 - 5 = 25) must be excluded
    assert not seg.background_mask[128, 25]
    # Far corner (5, 5) must be clean background
    assert seg.background_mask[5, 5]
    assert not seg.crowded_fov


@pytest.mark.skipif(
    not RAW_12UJ_PATH.exists(),
    reason="Missing real XRCC1 12uJ .lif file in data/raw/",
)
def test_segment_real_xrcc1_series() -> None:
    """Integration test: segment real 2-cell XRCC1 series (`12uJ_01_02`)."""
    frames, meta = load_lif_series(RAW_12UJ_PATH, series="12uJ_01_02")
    cfg = PipelineConfig.from_yaml()

    preproc = preprocess_timelapse(frames, config=cfg, meta=meta)
    seg = segment_series(preproc, config=cfg, laser_coordinates=meta.laser_coordinates)

    assert seg.n_nuclei >= 1
    assert any(not a.qc_outside_nucleus for a in seg.roi_assignments)
    assert float(np.mean(seg.background_mask)) > 0.05


@pytest.mark.skipif(
    not RAW_53BP1_PATH.exists(),
    reason="Missing real 53BP1 .lif file in data/raw/",
)
def test_segment_real_53bp1_series() -> None:
    """Integration test: segment real 53BP1 series (`FRAP_001/FRAP Series11`)."""
    frames, meta = load_lif_series(RAW_53BP1_PATH, series=2)
    cfg = PipelineConfig.from_yaml()

    preproc = preprocess_timelapse(frames, config=cfg, meta=meta)
    seg = segment_series(preproc, config=cfg, laser_coordinates=meta.laser_coordinates)

    assert seg.n_nuclei >= 1
    assert len(seg.roi_assignments) == len(meta.laser_coordinates)
    assert seg.roi_assignments[0].nucleus_id is not None


def test_background_mask_handles_quantized_low_noise_background() -> None:
    """1-level ADC quantization noise on low-offset frames must not wipe out M_bg."""
    from focipy.segmentation import compute_background_mask

    img = np.full((128, 128), 3.0, dtype=np.float32)
    # 20% of background pixels sit 1 ADC level higher (value 4) -> MAD ~ 0
    rng = np.random.default_rng(7)
    noise_mask = rng.random((128, 128)) < 0.2
    img[noise_mask] = 4.0
    # Add one real nucleus (value 80) in the center
    yy, xx = np.ogrid[:128, :128]
    fg = (yy - 64) ** 2 + (xx - 64) ** 2 <= 18**2
    img[fg] = 80.0

    bg_mask, crowded = compute_background_mask(
        img, fg, pixel_size_um=0.24, bg_dilation_um=2.0
    )
    assert not crowded
    assert float(np.mean(bg_mask)) > 0.50
    assert not np.any(bg_mask & fg)

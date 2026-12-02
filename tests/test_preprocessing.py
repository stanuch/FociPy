"""Unit and integration tests for FociPy preprocessing (RAW/AUX split & QC)."""

from pathlib import Path

import numpy as np
import pytest

from focipy.config import PipelineConfig
from focipy.io_utils import load_lif_series
from focipy.preprocessing import (
    build_pre_bleach_reference,
    check_black_frames,
    check_saturation,
    ensure_tcyx,
    preprocess_timelapse,
)

RAW_08UJ_PATH = Path(
    "data/raw/XRCC1/2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_08uJ.lif"
)
RAW_12UJ_PATH = Path(
    "data/raw/XRCC1/2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif"
)


def test_ensure_tcyx_shapes() -> None:
    """Verify 2D, 3D, and 4D arrays normalize to `(T, C, Y, X)`."""
    assert ensure_tcyx(np.zeros((16, 16))).shape == (1, 1, 16, 16)
    assert ensure_tcyx(np.zeros((5, 16, 16))).shape == (5, 1, 16, 16)
    assert ensure_tcyx(np.zeros((5, 2, 16, 16))).shape == (5, 2, 16, 16)
    with pytest.raises(ValueError):
        ensure_tcyx(np.zeros((16,)))


def test_raw_is_untouched_and_readonly_while_aux_is_smoothed() -> None:
    """RAW pixels must remain identical and read-only; AUX is smoothed in 2D only."""
    rng = np.random.default_rng(42)
    frames = np.zeros((4, 2, 64, 64), dtype=np.uint8)
    frames[:, 0] = rng.integers(10, 40, size=(4, 64, 64), dtype=np.uint8)
    # Sharp focus spike only in frame 2 (post-bleach)
    frames[2, 0, 32, 32] = 220
    frames[:, 1] = 100  # transmitted channel

    cfg = PipelineConfig()
    cfg.preprocessing.apply_gaussian_aux = True
    cfg.preprocessing.gaussian_sigma_um = 0.18
    cfg.preprocessing.apply_median_aux = True

    res = preprocess_timelapse(frames, config=cfg, pixel_size_um=0.06)

    # 1. RAW is bit-for-bit identical to input Ch0 and protected against mutation
    assert np.array_equal(res.raw, frames[:, 0])
    assert res.raw.flags.writeable is False
    with pytest.raises(ValueError):
        res.raw[0, 0, 0] = 0

    # 2. AUX is smoothed in 2D (spike dampened, variance reduced)
    assert res.aux.dtype == np.float32
    assert res.gaussian_sigma_px == pytest.approx(3.0)
    assert float(res.aux[2, 32, 32]) < 220.0
    assert float(np.std(res.aux[0])) < float(np.std(res.raw[0]))

    # 3. No temporal leakage: spike in frame 2 must not alter frame 1 in AUX
    assert float(res.aux[1, 32, 32]) < 50.0

    # 4. Transmitted channel preserved and read-only
    assert res.transmitted is not None
    assert np.array_equal(res.transmitted, frames[:, 1])
    assert res.transmitted.flags.writeable is False


def test_check_saturation_global_and_masked() -> None:
    """Verify saturation detection both globally and inside an ROI mask."""
    stack = np.full((3, 20, 20), 50, dtype=np.uint8)
    # Saturate 4 pixels in frame 1 inside a 10x10 ROI mask (4/100 = 4% > 1%)
    stack[1, 5:7, 5:7] = 255

    roi_mask = np.zeros((20, 20), dtype=bool)
    roi_mask[2:12, 2:12] = True

    global_rep = check_saturation(stack, bit_depth=8, max_fraction=0.01)
    assert global_rep.max_possible_value == 255
    assert global_rep.saturated_pixels_per_frame == [0, 4, 0]
    assert global_rep.max_saturated_fraction == pytest.approx(4 / 400)
    assert global_rep.qc_saturated is False  # 1.0% is not strictly > 1.0%

    roi_rep = check_saturation(stack, bit_depth=8, mask=roi_mask, max_fraction=0.01)
    assert roi_rep.saturated_pixels_per_frame == [0, 4, 0]
    assert roi_rep.max_saturated_fraction == pytest.approx(4 / 100)
    assert roi_rep.qc_saturated is True


def test_build_pre_bleach_reference_uses_median() -> None:
    """Median across pre-bleach frames rejects single-frame hot-pixel outliers."""
    aux = np.full((5, 10, 10), 20.0, dtype=np.float32)
    aux[1, 5, 5] = 200.0  # single-frame outlier inside pre-bleach
    aux[3:, :, :] = 100.0  # post-bleach frames must be ignored

    ref = build_pre_bleach_reference(aux, pre_bleach_frames=3)
    assert ref.shape == (10, 10)
    assert ref[5, 5] == pytest.approx(20.0)

    # Post-only fallback (pre_bleach_frames=0) returns frame 0
    ref_post_only = build_pre_bleach_reference(aux, pre_bleach_frames=0)
    assert np.array_equal(ref_post_only, aux[0])


@pytest.mark.skipif(
    not RAW_12UJ_PATH.exists(),
    reason="Missing real .lif file in data/raw/",
)
def test_preprocess_real_lif_series() -> None:
    """Integration test: preprocess a real merged FRAP+Pb2 series from 12uJ.lif."""
    frames, meta = load_lif_series(RAW_12UJ_PATH, series="12uJ_01_02")
    cfg = PipelineConfig.from_yaml()

    preproc = preprocess_timelapse(frames, config=cfg, meta=meta)

    assert preproc.raw.shape == (25, 512, 512)
    assert preproc.aux.shape == (25, 512, 512)
    assert preproc.transmitted is not None
    assert preproc.transmitted.shape == (25, 512, 512)
    assert preproc.pre_bleach_frames == 3
    assert preproc.pixel_size_um == pytest.approx(0.060066, abs=1e-4)
    assert preproc.gaussian_sigma_px == pytest.approx(
        cfg.preprocessing.gaussian_sigma_um / preproc.pixel_size_um, abs=1e-3
    )
    assert preproc.saturation.bit_depth == 8
    assert preproc.saturation.max_possible_value == 255
    assert preproc.black_frames.qc_black_frames is False
    assert preproc.black_frames.n_black_frames == 0


def test_check_black_frames_synthetic() -> None:
    """Empty all-zero frames are flagged with exact indices."""
    stack = np.full((6, 16, 16), 25, dtype=np.uint8)
    clean = check_black_frames(stack)
    assert clean.qc_black_frames is False
    assert clean.n_black_frames == 0
    assert clean.first_black_frame is None

    stack[4:, :, :] = 0
    broken = check_black_frames(stack)
    assert broken.qc_black_frames is True
    assert broken.black_frame_indices == [4, 5]
    assert broken.n_black_frames == 2
    assert broken.first_black_frame == 4


@pytest.mark.skipif(
    not RAW_08UJ_PATH.exists(),
    reason="Missing real 08uJ .lif file in data/raw/",
)
def test_detect_black_frames_in_real_aborted_series() -> None:
    """Integration test: aborted 08uJ_04 series triggers qc_black_frames."""
    frames, meta = load_lif_series(RAW_08UJ_PATH, series="08uJ_04")
    preproc = preprocess_timelapse(frames, meta=meta)

    assert preproc.black_frames.qc_black_frames is True
    assert preproc.black_frames.first_black_frame == 4
    assert preproc.black_frames.n_black_frames == 19

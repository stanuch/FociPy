"""Unit tests for configuration loading, saving, and physical unit conversion."""

from pathlib import Path

import pytest

from focipy.config import PipelineConfig, um2_to_px2, um_to_px


def test_load_default_yaml() -> None:
    cfg = PipelineConfig.from_yaml()
    assert cfg.laser_wavelength_nm == 488
    assert cfg.protein_channel == 0
    assert cfg.transmitted_channel == 1
    assert cfg.segmentation_channel == 0
    assert cfg.kinetics.roi_radius_um == 1.0
    assert cfg.segmentation.method == "li_watershed"
    assert cfg.segmentation.min_nucleus_area_um2 == 40.0
    assert cfg.to_dict() == PipelineConfig().to_dict()


def test_physical_unit_conversions_across_resolutions() -> None:
    cfg = PipelineConfig.from_yaml()

    # The same 1.0 µm radius spans 2x as many pixels at 2x finer sampling.
    r_px_512 = cfg.roi_radius_px(pixel_size_um=0.06)
    r_px_1024 = cfg.roi_radius_px(pixel_size_um=0.03)
    assert r_px_512 == pytest.approx(16.6667, abs=1e-3)
    assert r_px_1024 == pytest.approx(2.0 * r_px_512, abs=1e-6)

    assert um_to_px(2.0, 0.1) == pytest.approx(20.0)
    assert um2_to_px2(40.0, 0.1) == pytest.approx(4000.0)

    with pytest.raises(ValueError):
        um_to_px(1.0, 0.0)
    with pytest.raises(ValueError):
        um2_to_px2(10.0, -0.05)


def test_yaml_roundtrip(tmp_path: Path) -> None:
    cfg = PipelineConfig(experiment_name="test_xrcc1_12uJ")
    cfg.kinetics.roi_radius_um = 1.5
    cfg.segmentation.min_nucleus_area_um2 = 50.0

    saved_path = cfg.to_yaml(tmp_path / "custom_config.yaml")
    assert saved_path.exists()

    reloaded = PipelineConfig.from_yaml(saved_path)
    assert reloaded.experiment_name == "test_xrcc1_12uJ"
    assert reloaded.kinetics.roi_radius_um == 1.5
    assert reloaded.segmentation.min_nucleus_area_um2 == 50.0
    assert reloaded.to_dict() == cfg.to_dict()


def test_to_yaml_with_directory_creates_config_yaml(tmp_path: Path) -> None:
    cfg = PipelineConfig(experiment_name="dir_export")
    saved_path = cfg.to_yaml(tmp_path / "run_01")
    assert saved_path == tmp_path / "run_01" / "config.yaml"
    assert PipelineConfig.from_yaml(saved_path).experiment_name == "dir_export"


def test_missing_yaml_raises_error(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        PipelineConfig.from_yaml(tmp_path / "does_not_exist.yaml")

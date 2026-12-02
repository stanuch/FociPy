"""Unit and integration tests for LIF metadata parsing and image I/O."""

import struct
from pathlib import Path

import numpy as np
import pytest

from focipy.io_utils import (
    catalog_lif_files,
    compute_file_hash,
    default_catalog_output_path,
    extract_lif_xml,
    find_images,
    find_series,
    load_image,
    load_lif_series,
    parse_lif_metadata,
    save_image,
)

RAW_12UJ_PATH = Path(
    "data/raw/XRCC1/2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif"
)


def _build_synthetic_lif_bytes(xml_text: str) -> bytes:
    xml_bytes = xml_text.encode("utf-16-le")
    xml_chars = len(xml_bytes) // 2
    header = struct.pack("<iibi", 0x70, len(xml_bytes) + 5, 0x2A, xml_chars)
    return header + xml_bytes


def test_parse_synthetic_lif_frap_and_pb2_merge(tmp_path: Path) -> None:
    sample_xml = (
        '<?xml version="1.0"?>'
        '<LMSDataContainerHeader Version="2">'
        '<Element Name="Experiment.lif"><Children>'
        '<Element Name="12uJ_cell01"><Children>'
        '<Element Name="FRAP Series01"><Data><Image>'
        "<ImageDescription>"
        "<Channels>"
        '<ChannelDescription LUTName="Yellow" Resolution="8"/>'
        '<ChannelDescription LUTName="Gray" Resolution="8"/>'
        "</Channels>"
        "<Dimensions>"
        '<DimensionDescription DimID="1" NumberOfElements="512" '
        'Length="5.12e-05" Unit="m"/>'
        '<DimensionDescription DimID="2" NumberOfElements="512" '
        'Length="5.12e-05" Unit="m"/>'
        '<DimensionDescription DimID="4" NumberOfElements="5" '
        'Length="40.0" Unit="s"/>'
        "</Dimensions>"
        "</ImageDescription>"
        '<Attachment Name="ContextDescription"><FRAPplus><Block_FRAP>'
        "<Block_FRAP_Time_List>"
        '<Block_FRAP_Time_Info FrameCount="2" IsMinimized="1" Time="10.0"/>'
        '<Block_FRAP_Time_Info FrameCount="1" IsMinimized="219" Time="0.264"/>'
        '<Block_FRAP_Time_Info FrameCount="3" IsMinimized="1" Time="10.0"/>'
        "</Block_FRAP_Time_List>"
        "<Block_FRAP_BleachPoint_Info><BleachPointSettingsDefinition><DCRoiPoints>"
        '<LMSDataContainerHeader><Element Name="DefaultBleachPointROISet"><Children>'
        '<Element Name="ROI1"><Data><ROISingle>'
        '<Vertices><P X="0" Y="0"/></Vertices>'
        '<Transformation><Translation X="5.12e-06" Y="-5.12e-06"/></Transformation>'
        '<Attachment Name="BLEACH_POINT" Duration="264"/>'
        "</ROISingle></Data></Element>"
        "</Children></Element></LMSDataContainerHeader>"
        "</DCRoiPoints></BleachPointSettingsDefinition></Block_FRAP_BleachPoint_Info>"
        "</Block_FRAP></FRAPplus></Attachment>"
        "</Image></Data></Element>"
        '<Element Name="FRAP Pb2 Series02"><Data><Image>'
        "<ImageDescription>"
        "<Channels>"
        '<ChannelDescription LUTName="Yellow" Resolution="8"/>'
        '<ChannelDescription LUTName="Gray" Resolution="8"/>'
        "</Channels>"
        "<Dimensions>"
        '<DimensionDescription DimID="1" NumberOfElements="512" '
        'Length="5.12e-05" Unit="m"/>'
        '<DimensionDescription DimID="2" NumberOfElements="512" '
        'Length="5.12e-05" Unit="m"/>'
        '<DimensionDescription DimID="4" NumberOfElements="3" '
        'Length="60.0" Unit="s"/>'
        "</Dimensions>"
        "</ImageDescription>"
        "</Image></Data></Element>"
        "</Children></Element></Children></Element></LMSDataContainerHeader>"
    )
    lif_file = tmp_path / "synthetic.lif"
    lif_file.write_bytes(_build_synthetic_lif_bytes(sample_xml))

    assert "DefaultBleachPointROISet" in extract_lif_xml(lif_file)

    merged_list = parse_lif_metadata(lif_file, merge_pb_series=True)
    assert len(merged_list) == 1
    meta = merged_list[0]

    # 5 frames from FRAP Series01 + 3 frames from FRAP Pb2 Series02 = 8 total.
    assert meta.is_merged is True
    assert meta.index_label == "0+1"
    assert meta.size_t == 8
    assert meta.pre_bleach_frames == 2
    assert meta.post_bleach_frames == 6
    assert meta.pixel_size_um == pytest.approx(0.1)

    # +5.12 µm offset in a 51.2 µm (512 px) FOV -> 256 + 51.2 = 307.2 px.
    assert len(meta.laser_coordinates) == 1
    roi = meta.laser_coordinates[0]
    assert roi.name == "ROI1"
    assert roi.x_px == pytest.approx(307.2, abs=0.1)
    assert roi.y_px == pytest.approx(204.8, abs=0.1)
    assert roi.duration_ms == 264.0

    # Lookup works by main index, merged sub-series index, parent name, and substring.
    assert find_series(merged_list, 0) == [meta]
    assert find_series(merged_list, 1) == [meta]
    assert find_series(merged_list, "12uJ_cell01") == [meta]
    assert find_series(merged_list, "Pb2") == [meta]


def test_invalid_lif_header_raises(tmp_path: Path) -> None:
    bad_file = tmp_path / "corrupt.lif"
    bad_file.write_bytes(b"not a lif file header")
    with pytest.raises(ValueError, match="magic bytes"):
        extract_lif_xml(bad_file)


def test_tiff_io_and_hash(tmp_path: Path) -> None:
    arr = np.zeros((4, 2, 32, 32), dtype=np.uint8)
    arr[:, 0, 10:20, 10:20] = 200
    tif_path = tmp_path / "sample.tif"

    save_image(arr, tif_path)
    loaded = load_image(tif_path)

    assert np.array_equal(arr, loaded)
    assert len(compute_file_hash(tif_path)) == 64
    assert find_images(tmp_path) == [tif_path]

    lif_stub = tmp_path / "dummy.lif"
    lif_stub.write_bytes(b"")
    with pytest.raises(ValueError, match="load_lif_series"):
        load_image(lif_stub)


@pytest.mark.skipif(
    not RAW_12UJ_PATH.exists(),
    reason="Integration test skipped: missing raw .lif file in data/raw/",
)
def test_real_lif_file_parsing_and_loading() -> None:
    series_list = parse_lif_metadata(
        RAW_12UJ_PATH, only_timelapse=True, merge_pb_series=True
    )
    assert len(series_list) >= 15

    first = series_list[0]
    # Series 12uJ_01_02 consists of 23 frames (FRAP) + 2 frames (Pb2) = 25 frames.
    assert first.parent_name == "12uJ_01_02"
    assert first.size_t == 25
    assert first.pre_bleach_frames == 3
    assert len(first.laser_coordinates) == 2

    frames, meta = load_lif_series(RAW_12UJ_PATH, series="12uJ_01_02")
    assert frames.shape == (25, 2, 512, 512)
    assert meta.size_t == 25
    for coord in meta.laser_coordinates:
        assert 0 <= coord.x_px < meta.size_x
        assert 0 <= coord.y_px < meta.size_y


def test_catalog_protein_group_time_split_and_output_names(tmp_path: Path) -> None:
    """protein_group skips date folders, time splits from date, outputs don't clash."""
    sample_xml = (
        '<?xml version="1.0"?>'
        '<LMSDataContainerHeader Version="2">'
        '<Element Name="Project"><Children>'
        '<Element Name="Cell01"><Children>'
        '<Element Name="FRAP Series01"><Data><Image>'
        "<ImageDescription><Dimensions>"
        '<DimensionDescription DimID="1" NumberOfElements="64" '
        'Length="6.4e-6" Unit="m"/>'
        '<DimensionDescription DimID="2" NumberOfElements="64" '
        'Length="6.4e-6" Unit="m"/>'
        '<DimensionDescription DimID="4" NumberOfElements="3" Length="20.0" Unit="s"/>'
        "</Dimensions></ImageDescription>"
        "<TimeStampList>"
        '<TimeStamp HighInteger="31234567" LowInteger="0"/>'
        '<TimeStamp HighInteger="31234567" LowInteger="100000000"/>'
        '<TimeStamp HighInteger="31234567" LowInteger="200000000"/>'
        "</TimeStampList>"
        "</Image></Data></Element>"
        "</Children></Element></Children></Element></LMSDataContainerHeader>"
    )
    raw_dir = tmp_path / "raw"
    date_dir = raw_dir / "XRCC1" / "2026-02-26"
    date_dir.mkdir(parents=True)
    lif_path = date_dir / "2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif"
    lif_path.write_bytes(_build_synthetic_lif_bytes(sample_xml))

    # Scanning root, protein dir, date dir, or single file must all give "XRCC1"
    for target in (raw_dir, raw_dir / "XRCC1", date_dir, lif_path):
        df = catalog_lif_files(target)
        assert len(df) == 1
        assert df.loc[0, "protein_group"] == "XRCC1"
        assert "acquisition_time" in df.columns
        assert "acquisition_datetime" not in df.columns
        assert len(str(df.loc[0, "experiment_date"])) == 10
        assert len(str(df.loc[0, "acquisition_time"])) == 8

    # Default output names are distinct per scanned directory / file
    out_raw = default_catalog_output_path(raw_dir)
    out_xrcc1 = default_catalog_output_path(raw_dir / "XRCC1")
    out_date = default_catalog_output_path(date_dir)
    out_file = default_catalog_output_path(lif_path)
    out_static = default_catalog_output_path(raw_dir / "XRCC1", include_static=True)

    assert out_raw.name == "catalog_raw.csv"
    assert out_xrcc1.name == "catalog_XRCC1.csv"
    assert out_date.name == "catalog_XRCC1_2026-02-26.csv"
    assert out_file.name == "catalog_2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.csv"
    assert out_static.name == "catalog_XRCC1_all.csv"
    assert len({out_raw, out_xrcc1, out_date, out_file, out_static}) == 5


def test_parse_non_atl_flat_hardware_records(tmp_path: Path) -> None:
    """Non-FRAP xyt series parse laser, PMT gain, emission band, speed, and mag."""
    sample_xml = (
        '<?xml version="1.0"?>'
        '<LMSDataContainerHeader Version="2">'
        '<Element Name="Project"><Children>'
        '<Element Name="Pos001_S003"><Data><Image>'
        "<ImageDescription><Dimensions>"
        '<DimensionDescription DimID="1" NumberOfElements="512" '
        'Length="3.07e-5" Unit="m"/>'
        '<DimensionDescription DimID="2" NumberOfElements="512" '
        'Length="3.07e-5" Unit="m"/>'
        '<DimensionDescription DimID="4" NumberOfElements="15" Length="900" Unit="s"/>'
        "</Dimensions></ImageDescription>"
        '<Attachment Name="HardwareSettingList"><HardwareSetting>'
        "<ScannerSetting>"
        '<ScannerSettingRecord Identifier="dblZoom" Variant="8"/>'
        '<ScannerSettingRecord Identifier="dblPinholeAiry" Variant="3.0"/>'
        '<ScannerSettingRecord Identifier="nAverageLine" Variant="2"/>'
        "</ScannerSetting>"
        "<FilterSetting>"
        '<FilterSettingRecord ObjectName="Visible AOTF-8" Attribute="Intensity" '
        'Variant="30.0" Description="AOTF (514)"/>'
        '<FilterSettingRecord ObjectName="PMT 3" Attribute="State" Variant="Active"/>'
        '<FilterSettingRecord ObjectName="PMT 3" Attribute="HighVoltage" '
        'Variant="905.0"/>'
        '<FilterSettingRecord ObjectName="SP Mirror Channel 3" '
        'Attribute="Wavelength" Variant="541.7" '
        'Description="SP Mirror Channel 3 (left)"/>'
        '<FilterSettingRecord ObjectName="SP Mirror Channel 3" '
        'Attribute="Wavelength" Variant="706.1" '
        'Description="SP Mirror Channel 3 (right)"/>'
        '<FilterSettingRecord ObjectName="Scan Head" Attribute="Speed" '
        'Variant="100"/>'
        '<FilterSettingRecord ObjectName="DMI6000 Turret" Attribute="Objective" '
        'Variant="HCX PL APO CS  63.0x1.40 OIL  UV"/>'
        "</FilterSetting>"
        "</HardwareSetting></Attachment>"
        "</Image></Data></Element>"
        "</Children></Element></LMSDataContainerHeader>"
    )
    lif_path = tmp_path / "multifov.lif"
    lif_path.write_bytes(_build_synthetic_lif_bytes(sample_xml))

    series = parse_lif_metadata(lif_path)
    assert len(series) == 1
    meta = series[0]
    assert meta.imaging_laser_nm == 514
    assert meta.imaging_laser_pct == pytest.approx(30.0)
    assert meta.detector_gain_v == pytest.approx(905.0)
    assert meta.emission_band_nm == "542-706"
    assert meta.scan_speed_hz == 100
    assert meta.magnification == pytest.approx(63.0)
    assert meta.zoom == pytest.approx(8.0)
    assert meta.pinhole_airy == pytest.approx(3.0)
    assert meta.line_average == 2

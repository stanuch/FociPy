"""Reading Leica `.lif` files: metadata parsing, pixel loading, and cataloging.

A `.lif` file starts with a short binary header followed by a UTF-16 XML
document describing every image series (dimensions, timestamps, FRAP settings,
hardware). Parsing that XML is cheap, so all metadata functions read only the
header. Pixel data is read through `readlif` only when a series is loaded.

Leica's FRAP Wizard splits one experiment into sibling series
(`FRAP Series`, `FRAP Pb2 Series`, `FRAP Pb3 Series`) that live in the same
folder of the project tree. By default they are merged into one
`LifSeriesMetadata` whose time axis spans all phases.
"""

from __future__ import annotations

import hashlib
import logging
import re
import struct
import xml.etree.ElementTree as ET
from collections.abc import Sequence
from dataclasses import asdict, dataclass, field
from datetime import datetime, timedelta
from pathlib import Path
from typing import TYPE_CHECKING, Any, NamedTuple

import numpy as np

if TYPE_CHECKING:
    import pandas as pd

logger = logging.getLogger(__name__)

TIFF_EXTENSIONS = {".tif", ".tiff"}
SUPPORTED_EXTENSIONS = {".lif", *TIFF_EXTENSIONS}

# Binary header layout: int32 magic (0x70), int32 block size, int8 test byte
# (0x2A), int32 length of the XML that follows, counted in UTF-16 characters.
_LIF_HEADER = struct.Struct("<iibi")
_LIF_MAGIC = 0x70
_LIF_TEST_BYTE = 0x2A

# Values of DimensionDescription/@DimID used by Leica.
_DIM_X, _DIM_Y, _DIM_Z, _DIM_T = "1", "2", "3", "4"

_UNIT_TO_METERS = {"m": 1.0, "mm": 1e-3, "um": 1e-6, "µm": 1e-6, "μm": 1e-6}

# TimeStamp elements hold a Windows FILETIME: 100 ns ticks since 1601-01-01.
_FILETIME_EPOCH = datetime(1601, 1, 1)
_FILETIME_TICK_S = 1e-7
# Any FILETIME after ~1632 is > 1e9 s. Smaller values are relative times
# and cannot be turned into a calendar date.
_FILETIME_MIN_ABSOLUTE_S = 1e9

# In Block_FRAP_Time_List the bleach step is the entry flagged with
# IsMinimized="219"; every other entry is an imaging phase (pre-bleach, Pb1...).
# Determined empirically from our LAS AF exports.
_FRAP_BLEACH_STEP_FLAG = "219"

# Detector channel skipped when looking for the active fluorescence detector
# (non-fluorescence detector in our SP5 settings; re-check for other scopes).
_NON_FLUORESCENCE_DETECTOR_CHANNEL = "100"


@dataclass
class LaserCoordinate:
    """Laser microirradiation (bleach) point extracted from LIF metadata."""

    name: str
    x_px: float
    y_px: float
    # Offset from the image center in meters, as stored by Leica.
    x_m: float
    y_m: float
    duration_ms: float | None = None


@dataclass
class LifSeriesMetadata:
    """Metadata of one image series, or of a merged FRAP + Pb2/Pb3 group."""

    # Position of the series in the file (snapshots included). This is the
    # same index `readlif.LifFile.get_image()` expects.
    index: int
    name: str
    # Path inside the LAS project tree, e.g. "12uJ_01_02/FRAP Series01".
    full_path: str
    parent_name: str | None
    size_x: int
    size_y: int
    size_z: int
    size_t: int
    size_c: int
    pixel_size_x_um: float | None
    pixel_size_y_um: float | None
    # Seconds since the first frame; spans all phases of a merged series.
    frame_times_s: list[float] = field(default_factory=list)
    time_interval_s: float | None = None
    pb2_interval_s: float | None = None
    pre_bleach_frames: int = 0
    # Frame count planned in the FRAP Wizard. More than `size_t` means the
    # acquisition was stopped early.
    expected_frames: int = 0
    laser_coordinates: list[LaserCoordinate] = field(default_factory=list)
    is_snapshot: bool = False
    associated_snapshots: list[str] = field(default_factory=list)
    # One entry per original series. A non-merged series has a single entry.
    sub_series_indices: list[int] = field(default_factory=list)
    sub_series_names: list[str] = field(default_factory=list)
    sub_series_frame_counts: list[int] = field(default_factory=list)
    # Absolute acquisition time of the first frame (seconds since 1601-01-01).
    first_timestamp_s: float | None = None
    acquisition_datetime: str | None = None
    zoom: float | None = None
    magnification: float | None = None
    scan_speed_hz: int | None = None
    line_average: int | None = None
    pinhole_airy: float | None = None
    imaging_laser_nm: int | None = None
    imaging_laser_pct: float | None = None
    bleach_laser_nm: int | None = None
    bleach_laser_pct: float | None = None
    emission_band_nm: str | None = None
    detector_gain_v: float | None = None
    bit_depth: int | None = None
    channel_luts: list[str] = field(default_factory=list)

    @property
    def index_label(self) -> str:
        """Human-readable index, e.g. `"3+4"` for a merged FRAP + Pb2 series."""
        return "+".join(str(i) for i in self.sub_series_indices) or str(self.index)

    @property
    def pixel_size_um(self) -> float | None:
        """Pixel size along X (pixels are assumed to be square)."""
        return self.pixel_size_x_um

    @property
    def fov_width_um(self) -> float | None:
        if not self.pixel_size_x_um:
            return None
        return round(self.size_x * self.pixel_size_x_um, 2)

    @property
    def fov_height_um(self) -> float | None:
        if not self.pixel_size_y_um:
            return None
        return round(self.size_y * self.pixel_size_y_um, 2)

    @property
    def total_duration_s(self) -> float | None:
        return round(self.frame_times_s[-1], 2) if self.frame_times_s else None

    @property
    def post_bleach_frames(self) -> int:
        return max(0, self.size_t - self.pre_bleach_frames)

    @property
    def n_irradiated_cells(self) -> int:
        return len(self.laser_coordinates)

    @property
    def bleach_duration_ms(self) -> float | None:
        if not self.laser_coordinates:
            return None
        return self.laser_coordinates[0].duration_ms

    @property
    def is_merged(self) -> bool:
        return len(self.sub_series_indices) > 1

    @property
    def is_timelapse(self) -> bool:
        return self.size_t > 1 and not self.is_snapshot

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


class _Axis(NamedTuple):
    size: int
    pixel_size_um: float | None
    length_m: float


class _Timing(NamedTuple):
    frame_times_s: list[float]
    interval_s: float | None
    first_timestamp_s: float | None
    acquisition_datetime: str | None


class _FrapSettings(NamedTuple):
    pre_bleach_frames: int
    expected_frames: int
    laser_coordinates: list[LaserCoordinate]
    bleach_laser_nm: int | None
    bleach_laser_pct: float | None


_NO_TIMING = _Timing([], None, None, None)
_NO_FRAP = _FrapSettings(0, 0, [], None, None)


def extract_lif_xml(path: str | Path) -> str:
    """Read only the XML metadata block from a binary Leica `.lif` file."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"LIF file not found: {path}")

    with open(path, "rb") as f:
        header = f.read(_LIF_HEADER.size)
        if len(header) < _LIF_HEADER.size:
            raise ValueError(f"Invalid .lif file (header too short): {path}")
        magic, _block_size, test_byte, xml_char_count = _LIF_HEADER.unpack(header)
        if magic != _LIF_MAGIC or test_byte != _LIF_TEST_BYTE:
            raise ValueError(f"Invalid .lif header magic bytes in {path.name}")
        return f.read(xml_char_count * 2).decode("utf-16-le", errors="replace")


def _parse_axis(dimension: dict[str, str]) -> _Axis:
    n_elements = int(dimension.get("NumberOfElements", 1) or 1)
    unit_scale = _UNIT_TO_METERS.get(dimension.get("Unit", "").strip(), 0.0)
    length_m = abs(float(dimension.get("Length", 0.0) or 0.0)) * unit_scale
    # TODO: readlif computes the pixel size as Length / (N - 1), i.e. treats
    # Length as the distance between the first and last pixel centers. We use
    # Length / N (a ~0.2 % difference at 512 px). Check against LAS X before
    # publishing absolute distances.
    if n_elements > 0 and length_m > 0:
        pixel_size_um = round(length_m * 1e6 / n_elements, 6)
    else:
        pixel_size_um = None
    return _Axis(n_elements, pixel_size_um, length_m)


def _parse_timing(
    image_el: ET.Element, size_c: int, size_z: int, size_t: int
) -> _Timing:
    timestamp_els = image_el.findall("./TimeStampList/TimeStamp")
    if not timestamp_els:
        # No per-frame timestamps: assume even spacing over the T axis length.
        t_dim = image_el.find(
            f"./ImageDescription/Dimensions/DimensionDescription[@DimID='{_DIM_T}']"
        )
        total_s = float(t_dim.get("Length", 0) or 0) if t_dim is not None else 0.0
        if size_t > 1 and total_s > 0:
            interval = total_s / (size_t - 1)
            times = [round(i * interval, 4) for i in range(size_t)]
            return _Timing(times, round(interval, 4), None, None)
        return _NO_TIMING

    # Reassemble the 64-bit FILETIME from its two 32-bit halves; masking the
    # low word protects against signed int32 exports when bit 31 is set.
    timestamps_s = [
        (
            (int(ts.get("HighInteger", 0)) << 32)
            | (int(ts.get("LowInteger", 0)) & 0xFFFFFFFF)
        )
        * _FILETIME_TICK_S
        for ts in timestamp_els
    ]
    # Leica writes one timestamp per plane (C x Z per time point), so take
    # every (C*Z)-th value to get one timestamp per frame.
    planes_per_frame = max(1, size_c * size_z)
    if size_t > 0 and len(timestamps_s) >= size_t * planes_per_frame:
        frame_starts = [timestamps_s[t * planes_per_frame] for t in range(size_t)]
    else:
        frame_starts = timestamps_s[:size_t]
    if not frame_starts:
        return _NO_TIMING

    t0 = frame_starts[0]
    acquisition_datetime = None
    if t0 > _FILETIME_MIN_ABSOLUTE_S:
        acquisition_dt = _FILETIME_EPOCH + timedelta(seconds=t0)
        acquisition_datetime = acquisition_dt.strftime("%Y-%m-%d %H:%M:%S")

    relative_times = [round(t - t0, 4) for t in frame_starts]
    interval = (
        round(float(np.median(np.diff(relative_times))), 4)
        if len(relative_times) > 1
        else None
    )
    return _Timing(relative_times, interval, t0, acquisition_datetime)


def _count_frap_frames(frap_el: ET.Element) -> tuple[int, int]:
    """Return `(pre_bleach_frames, expected_frames)` from the FRAP time plan."""
    pre_bleach = 0
    expected = 0
    bleach_seen = False
    for phase in frap_el.findall("./Block_FRAP_Time_List/Block_FRAP_Time_Info"):
        if phase.get("IsMinimized") == _FRAP_BLEACH_STEP_FLAG:
            bleach_seen = True
            continue
        frame_count = int(phase.get("FrameCount", 0) or 0)
        expected += frame_count
        if not bleach_seen:
            pre_bleach += frame_count
    return pre_bleach, expected


def _parse_bleach_laser(frap_el: ET.Element) -> tuple[int | None, float | None]:
    """Return `(wavelength_nm, intensity_pct)` of the first active bleach line."""
    bleach_info = frap_el.find("./Block_FRAP_BleachPoint_Info")
    if bleach_info is None:
        return None, None
    for line in bleach_info.findall(".//LaserLineSetting"):
        intensity = float(line.get("IntensityDev", 0) or 0)
        if intensity > 0:
            return int(float(line.get("LaserLine", 0) or 0)), round(intensity, 2)
    return None, None


def _parse_bleach_points(
    frap_el: ET.Element, x_axis: _Axis, y_axis: _Axis
) -> list[LaserCoordinate]:
    roi_path = (
        "./Block_FRAP_BleachPoint_Info/BleachPointSettingsDefinition"
        "/DCRoiPoints/LMSDataContainerHeader/Element/Children/Element"
    )
    points: list[LaserCoordinate] = []
    for roi_el in frap_el.findall(roi_path):
        roi = roi_el.find("./Data/ROISingle")
        translation = (
            roi.find("./Transformation/Translation") if roi is not None else None
        )
        if roi is None or translation is None:
            continue

        # Point position = ROI translation + (optional) first vertex offset,
        # both in meters relative to the image center.
        vertex = roi.find("./Vertices/P")
        x_m = float(translation.get("X", 0))
        y_m = float(translation.get("Y", 0))
        if vertex is not None:
            x_m += float(vertex.get("X", 0))
            y_m += float(vertex.get("Y", 0))

        attachment = roi.find("./Attachment[@Name='BLEACH_POINT']")
        duration_ms = (
            float(attachment.attrib["Duration"])
            if attachment is not None and "Duration" in attachment.attrib
            else None
        )
        points.append(
            LaserCoordinate(
                name=roi_el.get("Name", f"ROI{len(points) + 1}"),
                x_px=round(_center_offset_to_px(x_m, x_axis), 2),
                y_px=round(_center_offset_to_px(y_m, y_axis), 2),
                x_m=x_m,
                y_m=y_m,
                duration_ms=duration_ms,
            )
        )
    return points


def _center_offset_to_px(offset_m: float, axis: _Axis) -> float:
    """Convert an offset from the image center (meters) to a pixel coordinate."""
    if axis.length_m <= 0 or axis.size <= 0:
        return float("nan")
    return axis.size / 2.0 + (offset_m / axis.length_m) * axis.size


def _parse_frap(
    image_el: ET.Element, series_name: str, x_axis: _Axis, y_axis: _Axis
) -> _FrapSettings:
    frap_el = image_el.find(
        "./Attachment[@Name='ContextDescription']/FRAPplus/Block_FRAP"
    )
    if frap_el is None:
        return _NO_FRAP

    # Pb2/Pb3 continuation series have no pre-bleach frames of their own, so the
    # frame plan is read from the main series only.
    if _is_post_bleach_phase(series_name):
        pre_bleach, expected = 0, 0
    else:
        pre_bleach, expected = _count_frap_frames(frap_el)

    bleach_nm, bleach_pct = _parse_bleach_laser(frap_el)
    points = _parse_bleach_points(frap_el, x_axis, y_axis)
    return _FrapSettings(pre_bleach, expected, points, bleach_nm, bleach_pct)


_AOTF_WL_RE = re.compile(r"AOTF\s*\((\d+(?:\.\d+)?)\)")
_PMT_CH_RE = re.compile(r"^PMT\s+(\d+)$")
_OBJ_MAG_RE = re.compile(r"(\d+(?:\.\d+)?)\s*x", re.IGNORECASE)


def _parse_flat_hardware_records(image_el: ET.Element) -> dict[str, Any]:
    """Parse hardware metadata from flat Scanner/FilterSettingRecord entries.

    Standard non-FRAP `xyt` and Mark & Find series in Leica LAS AF omit
    `ATLConfocalSettingDefinition` and instead store scanner, AOTF laser,
    PMT detector, spectral mirror, and objective settings in flat records.
    """
    hardware: dict[str, Any] = {}
    for record in image_el.findall(".//ScannerSettingRecord"):
        key, value = record.get("Identifier", ""), record.get("Variant", "")
        if not value:
            continue
        if key == "dblZoom":
            hardware["zoom"] = round(float(value), 2)
        elif key == "dblPinholeAiry":
            hardware["pinhole_airy"] = round(float(value), 2)
        elif key == "nAverageLine":
            hardware["line_average"] = int(float(value))

    filters = image_el.findall(".//FilterSettingRecord")
    active_pmt_ch: str | None = None
    pmt_gains: dict[str, float] = {}
    sp_bands: dict[str, dict[str, float]] = {}
    primary_laser: tuple[int, float] | None = None
    low_laser: tuple[int, float] | None = None

    for rec in filters:
        obj = rec.get("ObjectName", "")
        attr = rec.get("Attribute", "")
        val = rec.get("Variant", "")
        desc = rec.get("Description", "")
        if not val:
            continue

        if obj == "Scan Head" and attr == "Speed":
            hardware["scan_speed_hz"] = int(float(val))
        elif attr == "Objective":
            if mag_match := _OBJ_MAG_RE.search(val):
                hardware["magnification"] = round(float(mag_match.group(1)), 1)
        elif "AOTF" in obj and attr == "Intensity":
            intensity = float(val)
            if intensity > 0:
                if wl_match := _AOTF_WL_RE.search(desc):
                    pair = (int(float(wl_match.group(1))), round(intensity, 2))
                    if "Low" in obj:
                        low_laser = low_laser or pair
                    else:
                        primary_laser = primary_laser or pair
        elif pmt_match := _PMT_CH_RE.match(obj):
            ch = pmt_match.group(1)
            if attr == "State" and val.lower() == "active" and active_pmt_ch is None:
                active_pmt_ch = ch
            elif attr == "HighVoltage":
                pmt_gains[ch] = round(float(val), 1)
        elif obj.startswith("SP Mirror Channel ") and attr == "Wavelength":
            ch = obj.removeprefix("SP Mirror Channel ").strip()
            if "(left)" in desc:
                sp_bands.setdefault(ch, {})["left"] = float(val)
            elif "(right)" in desc:
                sp_bands.setdefault(ch, {})["right"] = float(val)

    chosen_laser = primary_laser or low_laser
    if chosen_laser is not None:
        hardware["imaging_laser_nm"], hardware["imaging_laser_pct"] = chosen_laser

    if active_pmt_ch is not None:
        if active_pmt_ch in pmt_gains:
            hardware["detector_gain_v"] = pmt_gains[active_pmt_ch]
        band = sp_bands.get(active_pmt_ch, {})
        if "left" in band and "right" in band:
            hardware["emission_band_nm"] = (
                f"{round(band['left'])}-{round(band['right'])}"
            )

    return hardware


def _parse_hardware(
    image_el: ET.Element, parent_el: ET.Element | None = None
) -> dict[str, Any]:
    """Extract scanner, detector and laser settings.

    Returned keys match `LifSeriesMetadata` field names, so the dict can be
    passed straight to the constructor.
    """
    hardware: dict[str, Any] = {}
    settings = image_el.find(".//ATLConfocalSettingDefinition")
    if settings is None and parent_el is not None:
        settings = parent_el.find("./Data//ATLConfocalSettingDefinition")
        if settings is None:
            settings = parent_el.find("./Attachment//ATLConfocalSettingDefinition")

    if settings is None:
        return _parse_flat_hardware_records(image_el)

    if zoom := settings.get("Zoom"):
        hardware["zoom"] = round(float(zoom), 2)
    if magnification := settings.get("Magnification"):
        hardware["magnification"] = round(float(magnification), 1)
    if scan_speed := settings.get("ScanSpeed"):
        hardware["scan_speed_hz"] = int(float(scan_speed))
    if line_average := settings.get("LineAverage"):
        hardware["line_average"] = int(float(line_average))
    if pinhole := settings.get("PinholeAiry"):
        hardware["pinhole_airy"] = round(float(pinhole), 2)

    active_channel: str | None = None
    for detector in settings.findall("./DetectorList/Detector"):
        channel = detector.get("Channel", "")
        if (
            detector.get("IsActive") == "1"
            and channel != _NON_FLUORESCENCE_DETECTOR_CHANNEL
        ):
            active_channel = channel
            if gain := detector.get("Gain"):
                hardware["detector_gain_v"] = round(float(gain), 1)
            break

    # Look up the spectral emission window (nm) paired with that PMT channel.
    if active_channel:
        band = settings.find(f".//MultiBand[@Channel='{active_channel}']")
        if band is not None:
            left = band.get("LeftWorld")
            right = band.get("RightWorld")
            if left and right:
                hardware["emission_band_nm"] = (
                    f"{round(float(left))}-{round(float(right))}"
                )

    aotf_lines = settings.findall("./AotfList/Aotf/LaserLineSetting")
    for attr in ("IntensityDev", "IntensityLowDev"):
        for line in aotf_lines:
            intensity = float(line.get(attr, 0) or 0)
            if intensity > 0:
                hardware["imaging_laser_nm"] = int(float(line.get("LaserLine", 0) or 0))
                hardware["imaging_laser_pct"] = round(intensity, 2)
                return hardware
    return hardware


def _is_post_bleach_phase(series_name: str) -> bool:
    """True for continuation series such as `FRAP Pb2 Series03`."""
    return "pb" in series_name.lower()


def _merge_frap_group(group: list[LifSeriesMetadata]) -> list[LifSeriesMetadata]:
    """Merge one `FRAP Series` with its sibling `FRAP Pb2`/`Pb3` series.

    The main series is modified in place and returned as the only element.
    Groups that do not have exactly one main series are returned unchanged.
    """
    mains = [s for s in group if not _is_post_bleach_phase(s.name)]
    phases = [s for s in group if _is_post_bleach_phase(s.name)]
    if len(mains) != 1 or not phases:
        return group

    main = mains[0]
    phases.sort(key=lambda s: (s.first_timestamp_s or float("inf"), s.index))
    for phase in phases:
        if not phase.frame_times_s and phase.first_timestamp_s is None:
            # Empty placeholder series left behind when an experiment was aborted.
            continue

        if (
            main.first_timestamp_s is not None
            and phase.first_timestamp_s is not None
            and phase.frame_times_s
        ):
            # Both have absolute timestamps: keep the real gap between phases.
            offset_s = phase.first_timestamp_s - main.first_timestamp_s
            phase_times = [round(offset_s + t, 4) for t in phase.frame_times_s]
        elif main.frame_times_s and phase.frame_times_s:
            # No absolute clock: append right after the last frame, one interval later.
            gap_s = phase.time_interval_s or main.time_interval_s or 1.0
            start_s = main.frame_times_s[-1] + gap_s
            phase_times = [round(start_s + t, 4) for t in phase.frame_times_s]
        else:
            phase_times = []

        main.frame_times_s.extend(phase_times)
        main.size_t += phase.size_t
        if main.pb2_interval_s is None and phase.time_interval_s is not None:
            main.pb2_interval_s = phase.time_interval_s
        main.sub_series_indices.extend(phase.sub_series_indices)
        main.sub_series_names.extend(phase.sub_series_names)
        main.sub_series_frame_counts.extend(phase.sub_series_frame_counts)
        for snapshot in phase.associated_snapshots:
            if snapshot not in main.associated_snapshots:
                main.associated_snapshots.append(snapshot)

    return [main]


def _series_from_image(
    element: ET.Element,
    image_el: ET.Element,
    tree_path: tuple[str, ...],
    parent_el: ET.Element | None,
    index: int,
) -> LifSeriesMetadata:
    name = element.get("Name", "")
    dimensions = {
        dim.get("DimID", ""): dim.attrib
        for dim in image_el.findall(
            "./ImageDescription/Dimensions/DimensionDescription"
        )
    }
    channel_els = image_el.findall("./ImageDescription/Channels/ChannelDescription")
    size_c = max(1, len(channel_els))
    luts = [ch.get("LUTName", "") for ch in channel_els if ch.get("LUTName")]
    bit_depth = int(channel_els[0].get("Resolution", 8) or 8) if channel_els else None

    x_axis = _parse_axis(dimensions.get(_DIM_X, {}))
    y_axis = _parse_axis(dimensions.get(_DIM_Y, {}))
    size_z = int(dimensions.get(_DIM_Z, {}).get("NumberOfElements", 1) or 1)
    size_t = int(dimensions.get(_DIM_T, {}).get("NumberOfElements", 1) or 1)

    # Snapshots are screen grabs; besides the name, they give themselves away
    # by having their X axis measured in pixels instead of meters.
    x_unit = dimensions.get(_DIM_X, {}).get("Unit", "").strip().lower()
    is_snapshot = "snapshot" in name.lower() or x_unit == "pixel"

    timing = _parse_timing(image_el, size_c, size_z, size_t)
    frap = _parse_frap(image_el, name, x_axis, y_axis)
    hardware = {} if is_snapshot else _parse_hardware(image_el, parent_el)

    # Drop the top-level element (the project file name) from the tree path.
    relative_path = tree_path[1:] if len(tree_path) > 1 else tree_path
    return LifSeriesMetadata(
        index=index,
        name=name,
        full_path="/".join(relative_path),
        parent_name=relative_path[-2] if len(relative_path) > 1 else None,
        size_x=x_axis.size,
        size_y=y_axis.size,
        size_z=size_z,
        size_t=size_t,
        size_c=size_c,
        pixel_size_x_um=x_axis.pixel_size_um,
        pixel_size_y_um=y_axis.pixel_size_um,
        frame_times_s=timing.frame_times_s,
        time_interval_s=timing.interval_s,
        pre_bleach_frames=frap.pre_bleach_frames,
        expected_frames=frap.expected_frames,
        laser_coordinates=frap.laser_coordinates,
        is_snapshot=is_snapshot,
        sub_series_indices=[index],
        sub_series_names=[name],
        sub_series_frame_counts=[size_t],
        first_timestamp_s=timing.first_timestamp_s,
        acquisition_datetime=timing.acquisition_datetime,
        bleach_laser_nm=frap.bleach_laser_nm,
        bleach_laser_pct=frap.bleach_laser_pct,
        bit_depth=bit_depth,
        channel_luts=luts,
        **hardware,
    )


def _link_snapshots(all_series: list[LifSeriesMetadata]) -> None:
    """Attach snapshot paths to the acquisitions they belong to (in place).

    Snapshots are usually taken right before an acquisition (to pick the cell),
    so each one is attached to the next non-snapshot series. Snapshots collected
    before a static image carry over until the next timelapse. A snapshot taken
    right after a series in the same folder is attached to that series too.
    """
    pending: list[str] = []
    previous: LifSeriesMetadata | None = None
    for series in all_series:
        if series.is_snapshot:
            pending.append(series.full_path)
            if (
                previous is not None
                and series.parent_name
                and series.parent_name == previous.parent_name
            ):
                previous.associated_snapshots.append(series.full_path)
            continue

        for snapshot in pending:
            if snapshot not in series.associated_snapshots:
                series.associated_snapshots.append(snapshot)
        if series.is_timelapse:
            pending = []
        previous = series


def parse_lif_metadata(
    path: str | Path,
    exclude_snapshots: bool = True,
    only_timelapse: bool = False,
    merge_pb_series: bool = True,
) -> list[LifSeriesMetadata]:
    """Parse the XML header of a `.lif` file into `LifSeriesMetadata` objects."""
    root = ET.fromstring(extract_lif_xml(path))
    all_series: list[LifSeriesMetadata] = []
    # FRAP series grouped by the folder element that contains them; siblings in
    # one folder are the phases (main, Pb2, Pb3) of a single experiment.
    frap_groups: dict[int, list[LifSeriesMetadata]] = {}

    def visit(
        element: ET.Element,
        tree_path: tuple[str, ...],
        parent_el: ET.Element | None,
    ) -> None:
        name = element.get("Name", "")
        if name:
            tree_path = (*tree_path, name)
        image_el = element.find("./Data/Image")
        if image_el is not None:
            meta = _series_from_image(
                element, image_el, tree_path, parent_el, index=len(all_series)
            )
            all_series.append(meta)
            if not meta.is_snapshot and "frap" in name.lower():
                frap_groups.setdefault(id(parent_el), []).append(meta)

        for child in element.findall("./Children/Element"):
            visit(child, tree_path, element)

    for top_level in root.findall("./Element"):
        visit(top_level, (), None)

    _link_snapshots(all_series)

    if merge_pb_series:
        absorbed: set[int] = set()
        for group in frap_groups.values():
            if len(group) < 2:
                continue
            kept = {m.index for m in _merge_frap_group(group)}
            absorbed.update(m.index for m in group if m.index not in kept)
        all_series = [s for s in all_series if s.index not in absorbed]

    if exclude_snapshots:
        all_series = [s for s in all_series if not s.is_snapshot]
    if only_timelapse:
        all_series = [s for s in all_series if s.is_timelapse]
    return all_series


def find_series(
    series_list: Sequence[LifSeriesMetadata], selector: int | str
) -> list[LifSeriesMetadata]:
    """Return series matching an index or a name.

    An integer matches the series index or any of its merged sub-series
    indices. A string first matches exactly against the name, tree path or
    parent folder; if nothing matches exactly, it falls back to substring
    matching on the tree path and sub-series names.
    """
    if isinstance(selector, int):
        return [
            m
            for m in series_list
            if m.index == selector or selector in m.sub_series_indices
        ]
    exact = [m for m in series_list if selector in (m.name, m.full_path, m.parent_name)]
    if exact:
        return exact
    return [
        m
        for m in series_list
        if selector in m.full_path or any(selector in n for n in m.sub_series_names)
    ]


def _read_frame(lif_image: Any, t: int, n_channels: int) -> np.ndarray:
    """Read all channels of one time point as a `(C, Y, X)` array (z = 0 only)."""
    return np.stack(
        [np.asarray(lif_image.get_frame(z=0, t=t, c=c)) for c in range(n_channels)]
    )


def load_lif_series(
    path: str | Path,
    series: int | str,
    merge_pb_series: bool = True,
) -> tuple[np.ndarray, LifSeriesMetadata]:
    """Load pixel data `(T, C, Y, X)` and metadata of a series by index or name.

    With `merge_pb_series=True`, a `FRAP Series` and its `Pb2`/`Pb3` siblings
    are concatenated along T. Only the first Z plane is read.
    """
    from readlif.reader import LifFile

    path = Path(path)
    all_meta = parse_lif_metadata(
        path, exclude_snapshots=False, merge_pb_series=merge_pb_series
    )
    matches = find_series(all_meta, series)
    if not matches:
        if isinstance(series, int):
            raise IndexError(f"Series index {series} not found in {path.name}")
        raise KeyError(f"Series '{series}' not found in {path.name}")
    meta = matches[0]

    if meta.is_snapshot:
        raise ValueError(
            f"Series '{meta.full_path}' is a Snapshot and cannot be analyzed."
        )

    lif = LifFile(str(path))
    frames: list[np.ndarray] = []
    for sub_index, n_frames in zip(
        meta.sub_series_indices, meta.sub_series_frame_counts, strict=True
    ):
        lif_image = lif.get_image(sub_index)
        frames.extend(_read_frame(lif_image, t, meta.size_c) for t in range(n_frames))
    if not frames:
        raise ValueError(f"Series '{meta.full_path}' contains no frames.")
    return np.stack(frames), meta


def _classify_series(series: LifSeriesMetadata) -> tuple[str, str]:
    """Return `(series_type, status)` labels for the catalog."""
    if series.size_t <= 1:
        return ("z_stack" if series.size_z > 1 else "single_frame"), "static"

    is_frap = "frap" in series.name.lower() or series.n_irradiated_cells > 0
    if not is_frap:
        return "timelapse", "complete"
    # Two or fewer frames after the bleach: stopped almost immediately.
    if series.post_bleach_frames <= 2:
        return "FRAP_timelapse", "aborted"
    if series.expected_frames > 0 and series.size_t < series.expected_frames:
        return "FRAP_timelapse", "partial"
    return "FRAP_timelapse", "complete"


_DATE_DIR_RE = re.compile(r"^\d{4}[-_]\d{2}[-_]\d{2}$")
_ISO_MARKER_RE = re.compile(r"^\d{4}-\d{2}-\d{2}_[^_]+_([^_]+)_")
_GENERIC_DIR_NAMES = {"", "raw", "data", "processed", "tmp", "temp"}


def _infer_protein_group(lif_path: Path, root_dir: Path) -> str:
    """Infer the biological group directory, skipping YYYY-MM-DD date folders."""
    resolved_lif = lif_path.resolve()
    resolved_root = root_dir.resolve()
    cur = resolved_lif.parent

    while cur != cur.parent and _DATE_DIR_RE.match(cur.name):
        cur = cur.parent

    is_in_scope = (
        resolved_root.is_file()
        or cur == resolved_root
        or resolved_root in cur.parents
        or _DATE_DIR_RE.match(resolved_root.name) is not None
    )
    if is_in_scope and cur.name.lower() not in _GENERIC_DIR_NAMES:
        return cur.name

    match = _ISO_MARKER_RE.match(lif_path.name)
    if match:
        return match.group(1)
    return "root"


def default_catalog_output_path(
    root_dir: str | Path,
    include_static: bool = False,
    output_dir: str | Path = Path("data/processed"),
) -> Path:
    """Build a descriptive, non-colliding default CSV path for `focipy catalog`."""
    target = Path(root_dir).resolve()
    if target.is_file():
        label = target.stem
    elif (
        _DATE_DIR_RE.match(target.name)
        and target.parent.name.lower() not in _GENERIC_DIR_NAMES
    ):
        label = f"{target.parent.name}_{target.name}"
    else:
        label = target.name or "catalog"

    safe_label = re.sub(r"[^A-Za-z0-9._-]+", "_", label).strip("_") or "catalog"
    suffix = "_all" if include_static else ""
    return Path(output_dir) / f"catalog_{safe_label}{suffix}.csv"


def _catalog_row(
    series: LifSeriesMetadata,
    lif_path: Path,
    relative_file: Path,
    root_dir: Path,
) -> dict[str, Any]:
    protein_group = _infer_protein_group(lif_path, root_dir)
    if series.acquisition_datetime:
        experiment_date = series.acquisition_datetime[:10]
        acquisition_time = (
            series.acquisition_datetime[11:19]
            if len(series.acquisition_datetime) >= 19
            else ""
        )
    else:
        experiment_date = (
            lif_path.parent.name if _DATE_DIR_RE.match(lif_path.parent.name) else ""
        )
        acquisition_time = ""

    series_type, status = _classify_series(series)
    fov = (
        f"{series.fov_width_um:.2f}x{series.fov_height_um:.2f}"
        if series.fov_width_um and series.fov_height_um
        else None
    )
    laser_coords = "; ".join(
        f"{c.name}({c.x_px:.1f},{c.y_px:.1f})" for c in series.laser_coordinates
    )
    return {
        "protein_group": protein_group,
        "experiment_date": experiment_date,
        "acquisition_time": acquisition_time,
        "file_name": lif_path.name,
        "file_path": str(relative_file),
        "series_index": series.index,
        "merged_indices": series.index_label,
        "merged_series_names": " + ".join(series.sub_series_names),
        "experiment_label": series.parent_name or "",
        "series_name": series.name,
        "full_path": series.full_path,
        "series_type": series_type,
        "status": status,
        "resolution_xy": f"{series.size_x}x{series.size_y}",
        "size_x": series.size_x,
        "size_y": series.size_y,
        "size_z": series.size_z,
        "size_c": series.size_c,
        "total_frames_t": series.size_t,
        "expected_frames_t": series.expected_frames or series.size_t,
        "phase_frames": "+".join(str(n) for n in series.sub_series_frame_counts),
        "pre_bleach_frames": series.pre_bleach_frames,
        "post_bleach_frames": series.post_bleach_frames,
        "pixel_size_um": series.pixel_size_um,
        "fov_um": fov,
        "total_duration_s": series.total_duration_s,
        "pb1_interval_s": series.time_interval_s,
        "pb2_interval_s": series.pb2_interval_s,
        "n_irradiated_cells": series.n_irradiated_cells,
        "bleach_duration_ms": series.bleach_duration_ms,
        "laser_coords_px": laser_coords,
        "bleach_laser_nm": series.bleach_laser_nm,
        "bleach_laser_pct": series.bleach_laser_pct,
        "imaging_laser_nm": series.imaging_laser_nm,
        "imaging_laser_pct": series.imaging_laser_pct,
        "emission_band_nm": series.emission_band_nm,
        "detector_gain_v": series.detector_gain_v,
        "zoom": series.zoom,
        "magnification": series.magnification,
        "pinhole_airy": series.pinhole_airy,
        "scan_speed_hz": series.scan_speed_hz,
        "line_average": series.line_average,
        "bit_depth": series.bit_depth,
        "channel_luts": "+".join(series.channel_luts),
        "associated_snapshots_count": len(series.associated_snapshots),
        "associated_snapshots": "; ".join(series.associated_snapshots),
    }


def catalog_lif_files(
    root_dir: str | Path,
    output_csv: str | Path | None = None,
    only_timelapse: bool = True,
    merge_pb_series: bool = True,
) -> pd.DataFrame:
    """Scan a directory (or a single `.lif` file) and tabulate all series."""
    import pandas as pd

    root_dir = Path(root_dir)
    if not root_dir.exists():
        raise FileNotFoundError(f"Directory not found: {root_dir}")

    if root_dir.is_file() and root_dir.suffix.lower() == ".lif":
        lif_files = [root_dir]
    else:
        lif_files = sorted(root_dir.rglob("*.lif"))

    rows: list[dict[str, Any]] = []
    for lif_path in lif_files:
        if lif_path != root_dir and root_dir in lif_path.parents:
            relative_file = lif_path.relative_to(root_dir)
        else:
            relative_file = Path(lif_path.name)

        series_list = parse_lif_metadata(
            lif_path,
            exclude_snapshots=True,
            only_timelapse=only_timelapse,
            merge_pb_series=merge_pb_series,
        )
        rows.extend(
            _catalog_row(s, lif_path, relative_file, root_dir) for s in series_list
        )

    df = pd.DataFrame(rows)
    if output_csv is not None:
        out_path = Path(output_csv)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(out_path, index=False)
        logger.info("Saved LIF series catalog (%d rows) to %s", len(df), out_path)
    return df


def compute_file_hash(path: str | Path, algorithm: str = "sha256") -> str:
    """Return the hex digest of a file (for provenance records)."""
    digest = hashlib.new(algorithm)
    with open(path, "rb") as f:
        while chunk := f.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def load_image(path: str | Path) -> np.ndarray:
    """Read a TIFF image. Use `load_lif_series` for `.lif` files."""
    import tifffile

    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Image not found: {path}")
    suffix = path.suffix.lower()
    if suffix == ".lif":
        raise ValueError(f"Use load_lif_series() to read .lif files: {path.name}")
    if suffix not in TIFF_EXTENSIONS:
        raise ValueError(f"Unsupported format: '{path.suffix}'")
    return tifffile.imread(str(path))


def save_image(image: np.ndarray, path: str | Path) -> None:
    import tifffile

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tifffile.imwrite(str(path), image)


def find_images(directory: str | Path) -> list[Path]:
    """List `.lif` and TIFF files directly inside `directory` (not recursive)."""
    directory = Path(directory)
    if not directory.is_dir():
        raise FileNotFoundError(f"Directory not found: {directory}")
    return sorted(
        p
        for p in directory.iterdir()
        if p.is_file() and p.suffix.lower() in SUPPORTED_EXTENSIONS
    )

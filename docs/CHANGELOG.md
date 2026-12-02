# Changelog

All notable changes to the **FociPy** project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.5.0] - 2026-12-01

### Added

- **Stage 1: Dual-track RAW/AUX preprocessing & QC (`src/focipy/preprocessing.py`)**:
  - `preprocess_timelapse()` and `PreprocessedSeries` enforcing the *Never Mutate RAW* rule: isolates untouched fluorescence pixels into a read-only `(T, Y, X)` `raw` array, builds a separate 2D-smoothed `float32` `aux` track in physical units (`gaussian_sigma_um`, optional 3×3 median filter, zero temporal smoothing across `T`), and preserves the read-only transmitted-light channel (`Ch1`) for axial Z-drift QC.
  - `check_saturation()` (`SaturationReport`) quantifying detector saturation (`I >= 2^b - 1`) globally or inside arbitrary spatial/spatio-temporal masks (`qc_saturated`).
  - `check_black_frames()` (`BlackFrameReport`) detecting empty all-zero frames from aborted Leica LAS AF acquisitions (`qc_black_frames`, `first_black_frame`, `black_frame_indices`).
  - `build_pre_bleach_reference()` computing a robust pixel-wise median pre-irradiation reference image from `t_pre` frames, and `ensure_tcyx()` array shape normalization.
- **Stage 2: Static pre-bleach nuclear, endogenous-foci, and background segmentation (`src/focipy/segmentation.py`)**:
  - `segment_series()` and `SegmentationResult` operating on the pre-bleach `Ch0` reference image (no DAPI staining required).
  - `detect_endogenous_foci()`: per-nucleus robust `median + k * MAD` detection and Winsorizing of pre-existing bright nuclear bodies (e.g., G1 53BP1-NB) before nuclear thresholding and free-nucleoplasm estimation.
  - `segment_nuclei_classic()` (Li/Otsu thresholding on 99.5%-clipped intensities, nucleoli hole-filling, morphological opening, smoothed EDT Watershed splitting, physical area filtering in `µm²`) plus optional `segment_nuclei_cellpose()`.
  - `compute_background_mask()`: conservative background mask combining foreground objects with a low-threshold detector (`median + max(3.0 * MAD, 1.5)` ADC floor to prevent MAD collapse on low-offset 8-bit frames), exact Euclidean `bg_dilation_um` buffer exclusion, and `crowded_fov` QC flag (`< 5%` clean background).
  - `assign_rois_to_nuclei()`: maps Leica `LaserCoordinate` targets to segmented nuclei, raises `qc_outside_nucleus` and `qc_preexisting_focus_at_roi` flags, and identifies un-irradiated non-border `control_nucleus_ids`.
- **Viewer & CLI upgrades (`src/focipy/visualization.py`, `src/focipy/__main__.py`)**:
  - Multi-series browser with a channel-synchronized **Series Gallery** thumbnail dock widget (`[` / `]` navigation), multi-series selector (`-s 3 9 14` or `-s 3,9,14`), and side-by-side `--grid` comparison mode.
  - `--segment` flag in `focipy view` overlaying `Nuclei Labels`, `Endogenous Foci t_pre`, and `Background Mask` layers in Napari with visibility state persisted across series switches.
- **Standardized dataset organization & inventory (`docs/DATA_INVENTORY.md`)**:
  - Reorganized and renamed all 35 raw `.lif`/`.maf` files (~21 GB, 296 indexed timelapse series across XRCC1, 53BP1, WWE, external controls, and calibration sets) to an ISO-8601/FAIR ASCII naming scheme.
- **Expanded automated test suite**:
  - Added `tests/test_preprocessing.py`, `tests/test_segmentation.py`, and `tests/test_visualization.py` (29 total unit and real-data integration tests).

### Fixed

- **Non-FRAP hardware XML metadata recovery (`io_utils.py`)**:
  - Added `_parse_flat_hardware_records()` fallback for standard `xyt` / Mark & Find series that lack an `ATLConfocalSettingDefinition` block, recovering `imaging_laser_nm`, `imaging_laser_pct`, `detector_gain_v`, `emission_band_nm`, `scan_speed_hz`, and `magnification` from `FilterSettingRecord` entries (reducing missing hardware fields across all 296 cataloged series to `0%`), and added `IntensityLowDev` fallback for ATL AOTF records.
- **Catalog metadata & output naming (`io_utils.py`, `__main__.py`)**:
  - Fixed `protein_group` inference in `catalog_lif_files()` so scanning subdirectories (`data/raw/XRCC1`, `data/raw/XRCC1/2026-02-26`, or a single `.lif` file) skips `YYYY-MM-DD` date folders and resolves the true biological group (`XRCC1`, `53BP1`, `H2A`, etc.).
  - Replaced redundant `acquisition_datetime` CSV column with `acquisition_time` (`HH:MM:SS`) alongside `experiment_date` (`YYYY-MM-DD`) so the date is no longer duplicated.
  - Derived non-colliding default CSV filenames (`data/processed/catalog_<target>[_all].csv`) when `-o` is omitted so cataloging different folders or files does not overwrite previous exports.
- Replaced deprecated `skimage.morphology.binary_opening` calls with `skimage.morphology.opening` for `scikit-image >= 0.26` compatibility.
- Narrowed `scipy.ndimage` and `skimage.measure.label` union return types with `np.asarray(..., dtype=...)` in `segmentation.py` to eliminate Pylance static type warnings.

---

## [0.4.1] - 2026-11-25

### Changed

- **Physical spatial units in configuration (`config.py`, `config/default_config.yaml`)**:
  - Migrated all spatial pipeline parameters from raw pixels to physical micrometers (`µm` / `µm²`): `roi_radius_um`, `search_window_um`, `max_local_shift_um`, `min_nucleus_area_um2`, `max_nucleus_area_um2`, `min_nucleus_distance_um`, `bg_dilation_um`, and `gaussian_sigma_um`, ensuring consistent behavior across different image resolutions (`256×256`, `512×512`, `1024×1024`) and optical zoom levels.
  - Updated default channel mapping to match live-cell microirradiation acquisitions (`protein_channel: 0`, `transmitted_channel: 1`, `segmentation_channel: 0`) and added `fallback_pixel_size_um`.
  - Switched default segmentation strategy to `li_watershed` with pre-bleach endogenous foci masking options (`mask_endogenous_foci`, `endogenous_mad_threshold`) and SNR gating thresholds (`snr_track_threshold`, `snr_responder_threshold`).
- **Physical scale in viewers (`visualization.py`, `__main__.py`)**:
  - Updated `view_in_napari` for Napari `0.10.0` API by passing explicit physical layer units (`units=("s", "nm", "nm")` and `units=("nm", "nm")`) so the scale bar dynamically renders in `µm`/`nm` instead of `px` (with `scale_bar.box = True`).
  - Updated HUD overlay (`_format_hud_text`) and ROI layer labels to display physical scale (`nm/px`) and radius (`nm` + `px`).
  - Scaled `view_in_matplotlib` spatial axes (`extent`) to physical `nm` and replaced direct `Figure` attribute monkey-patching with a `close_event` callback for Pylance/Ruff compatibility.

### Added

- **Unit conversion helpers (`config.py`)**: `um_to_px()`, `um2_to_px2()`, `PipelineConfig.resolve_pixel_size_um()`, and `PipelineConfig.roi_radius_px()`.
- **Expanded test suite (`tests/test_config.py`)**: added `test_physical_unit_conversions_across_resolutions` verifying physical-to-pixel scaling across `512×512` and `1024×1024` grids.
- **Project documentation**: added comprehensive master project overview in `docs/PROJECT_OVERVIEW.md` (scientific context, literature benchmarks, critical audit of `docs/notes/`, two-level algorithm architecture, and implementation roadmap).

---

## [0.4.0] - 2026-11-09

### Added

- **YAML configuration & provenance (`config.py`)**:
  - Implemented `PipelineConfig` and typed sub-dataclasses (`SegmentationConfig`, `KineticsConfig`, `PreprocessingConfig`, `OutputConfig`) with `from_yaml`, `to_yaml`, `from_dict`, and `to_dict` serialization for reproducible analysis runs.
- **Fast binary Leica `.lif` XML parser & loader (`io_utils.py`)**:
  - `extract_lif_xml`: reads only the UTF-16-LE XML header directly from binary `.lif` files in milliseconds without loading pixel data.
  - `parse_lif_metadata`: extracts spatial calibration (`pixel_size_um`, `fov_um`), hardware/optical settings (`zoom`, `magnification`, `pinhole_airy`, `scan_speed_hz`, `line_average`, `detector_gain_v`, `emission_band_nm`, imaging & bleach laser wavelengths and powers), frame timestamps from 64-bit Windows `FILETIME` ticks, pre-bleach frame counts, and laser microirradiation coordinates (`LaserCoordinate`).
  - Automatic concatenation of multi-phase FRAP acquisitions (`FRAP Series` + `FRAP Pb2 Series` + `FRAP Pb3 Series`) along the time axis `T` (`merge_pb_series=True`), including filtering of empty placeholder `Pb2` series from aborted runs.
  - Automatic detection and filtering of uncalibrated screenshot series (`Snapshot`) while linking them to their parent experiments via `associated_snapshots`.
  - `load_lif_series`: loads and concatenates `(T, C, Y, X)` fluorescence arrays across merged FRAP sub-series by index or name.
  - `catalog_lif_files`: recursively scans `.lif` directories (e.g. `data/raw`) and exports a 38-column metadata inventory to CSV (`data/processed/raw_series_catalog.csv`).
- **Interactive visualization (`visualization.py`)**:
  - `view_in_napari` and `view_in_matplotlib`: interactive timelapse viewers with overlaid laser target crosshairs (`+`), circular ROI measurement regions, and real-time phase status (`PRE-BLEACH`, `POST-BLEACH (Pb1)`, `POST-BLEACH (Pb2)`).
  - `list_lif_series` and `view_lif_series` high-level inspection helpers.
- **Command-line interface (`__main__.py`)**:
  - Added `focipy info`, `focipy view`, `focipy catalog`, and `focipy help` subcommands with English bioinformatics-style manual and `--version` support.
- **Documentation**:
  - Documented `.lif` binary parsing, coordinate transformations, multi-phase FRAP merging, and configuration provenance in `docs/METHODS.md` and `docs/USAGE.md`.

---

## [0.3.1] - 2026-03-27

### Changed

- Rewrote `README.md` — cleaner structure, updated badges, installation instructions.
- Simplified `pyproject.toml` — fixed `build-backend`, minimal config.
- Activated `config/default_config.yaml` with real default values (was fully commented out).
- Cleaned up docstrings and TODO comments across modules.

### Added

- `__init__.py` — package docstring and `__version__` via `importlib.metadata`.
- `environment.yml` for conda environment setup.
- Ruff badge in README.

---

## [0.3.0] - 2026-03-09

### Changed

- **Architecture redesign**: Reoriented project from static foci counting to kinetics pipeline for timelapse microirradiation analysis.
- Replaced `foci_detection.py` with `kinetics.py` (ROI tracking, intensity extraction, normalization).
- Rewrote `quantification.py` stubs for kinetic curve statistics (t_half, I_max, I_plateau) instead of foci counting.
- Updated `io_utils.py` to target `.lif` support and metadata extraction.
- Updated `visualization.py` stubs for kinetics plots and QC panels.
- Updated `pipeline.py` stubs for kinetics-specific orchestration.

### Added

- New module stubs: `config.py`, `kinetics.py`, `reporting.py`.
- `config/default_config.yaml` – template for pipeline parameters.
- `pyproject.toml` – modern Python packaging (replaces `requirements.txt`).

### Removed

- `foci_detection.py` (DoG/LoG detection – not applicable for point microirradiation).

---

## [0.2.0] - 2026-02-24

### Changed

- **Project restructuring**: Migrated from flat `src/` to `src/focipy/` package (src layout).
- Replaced `requirements.txt` with `pyproject.toml` (editable install via `pip install -e .`).
- Replaced `analysis.py` with modular `io_utils.py` (pathlib, tifffile, logging, type hints).

### Added

- New modules (stubs): `preprocessing.py`, `quantification.py`, `visualization.py`, `pipeline.py`.
- `config.py` with dataclass-based configuration and YAML loading support.
- `__main__.py` entry point (`python -m focipy`).
- `config/default_config.yaml` with documented default parameters.
- `tests/conftest.py` with synthetic test image fixtures.
- 4 notebook templates: data exploration, segmentation comparison, foci detection tuning, validation plots.

### Removed

- `src/analysis.py` (logic moved to `io_utils.py`).
- `notebooks/exploration.ipynb` (replaced by structured templates).

---

## [0.1.0] - 2026-01-07

### Added

- Created the initial project structure (folders: `data/raw`, `data/processed`, `src`).
- Implemented basic Image I/O module:
  - Function to traverse directory structures and find experiment folders.
  - Function to load images using `OpenCV`.

### Notes

- Currently, the program only displays the raw image; no processing is applied yet.

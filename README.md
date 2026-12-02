<p align="center">
  <img src="docs/images/focipy_logo.png" alt="FociPy Logo" width="500">
</p>

![Version](https://img.shields.io/badge/Version-0.5.0-blue)
![Conda](https://img.shields.io/badge/Conda-conda--forge-44A833?logo=condaforge&logoColor=white)
![Python](https://img.shields.io/badge/Python-3.11+-3776AB?logo=python&logoColor=white)
![License](https://img.shields.io/badge/License-MIT-blue)
![Pytest](https://img.shields.io/badge/Tests-Pytest-0A9EDC?logo=pytest&logoColor=white)
![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)
![Google Gemini](https://img.shields.io/badge/AI_Assisted-Google_Gemini-white?logo=googlegemini&logoColor=white)
![Formats](https://img.shields.io/badge/Formats-Leica_.lif_%7C_OME--TIFF-E67E22)
![Napari](https://img.shields.io/badge/Viewer-Napari_0.10-0092FF)
![Stack](https://img.shields.io/badge/Stack-NumPy_%7C_SciPy_%7C_scikit--image-013243?logo=numpy&logoColor=white)
![Data](https://img.shields.io/badge/Data-Pandas_%7C_PyYAML-150458?logo=pandas&logoColor=white)

> [!NOTE]
> **Work in Progress**: FociPy is actively developed for an MSc thesis. Data ingestion, RAW/AUX preprocessing and QC, pre-bleach nuclear/endogenous/background segmentation, and interactive visualization (with `--segment` mask overlay) are operational. Rigid 2D drift registration (`registration.py`) and automated kinetics/modeling modules (`kinetics.py`, `quantification.py`) are next.

**FociPy** is a Python bioinformatics and bioimage analysis pipeline for quantifying the spatio-temporal dynamics of DNA repair protein accumulation (foci formation) following localized laser microirradiation in live cells.

Designed around **mRFP-XRCC1** (single-strand break repair scaffold) and **mCherry-53BP1** (double-strand break signaling factor) in HeLa cells, FociPy reads raw Leica confocal `.lif` and `.tif` timelapse files, extracts hardware and bleach-point metadata directly from binary XML headers, stitches multi-phase FRAP timelines, and provides interactive visualization and quantitative kinetic curves.


## Why FociPy?

In laser microirradiation experiments, a focused $488\text{ nm}$ laser pulse induces localized DNA lesions inside a cell nucleus. Fluorescently tagged repair proteins rapidly nucleate at the damage site, forming a repair focus whose intensity evolves over time.

Standard manual analysis in ImageJ/FIJI requires hand-drawing ROIs frame-by-frame, loses Leica FRAP protocol metadata, struggles with nuclear drift over 20-minute recordings, and does not scale across dose–response datasets. **FociPy** automates this workflow while preserving a complete audit trail of optical and hardware parameters.

To account for cell-to-cell expression variability (transient transfection) and imaging photobleaching without nucleoplasmic pool-depletion bias, fluorescence intensity is double-normalized against the whole-nucleus signal (including the ROI) and pre-bleach baseline:

$$I_{\text{norm}}(t) = \frac{I_{\text{ROI}}(t) - I_{\text{bg}}(t)}{I_{\text{nuc}}(t) - I_{\text{bg}}(t)} \Bigg/ \left\langle \frac{I_{\text{ROI}} - I_{\text{bg}}}{I_{\text{nuc}} - I_{\text{bg}}} \right\rangle_{t_{\text{pre}}}$$

## Pipeline Architecture

```mermaid
flowchart LR
    A["Raw Leica .lif / .tif"] --> B["Binary & XML Parser\n(io_utils.py)"]
    B --> C["Dual-Track RAW / AUX & QC\n(preprocessing.py)"]
    C --> D["Pre-Bleach Segmentation\nNuclei, Endogenous, BG\n(segmentation.py)"]
    C --> E["Interactive Napari Viewer\nGallery, Grid & Masks\n(visualization.py)"]
    D --> E
    D --> F["2D Drift Registration\n& Z-Drift QC\n(planned)"]
    F --> G["Normalized Kinetics\n& Morphology\n(planned)"]
    G --> H["Biophysical Models\n& Cohort Stats\n(planned)"]
```

## Key Features

* **Fast Native Leica `.lif` Header Parser** — Extracts UTF-16-LE XML metadata directly from binary `.lif` headers in milliseconds without loading gigabytes of pixel data into RAM.
* **Automatic Laser Target (`BLEACH_POINT`) Extraction** — Reads exact microirradiation coordinates (`ROI1..ROIn`), pulse duration ($\text{ms}$), AOTF laser power ($\%$), and pre-bleach frame counts directly from Leica FRAP Wizard metadata, converting physical scanner offsets ($\text{m}$) into image pixel coordinates $(x_{\text{px}}, y_{\text{px}})$.
* **Multi-Phase Timeline Stitching (`FRAP Series` + `FRAP Pb2/Pb3`)** — Automatically merges fast early-phase recordings (*FlyMode* `Pb1`) and slower late-phase recordings (`Pb2`) into a single continuous 4D `(T, C, Y, X)` array and unified time axis $t$.
* **Dual-Track RAW/AUX Preprocessing & QC (`preprocessing.py`)** — Isolates untouched, read-only fluorescence pixels (`raw`) for quantitative intensity measurements from a 2D-smoothed auxiliary track (`aux`) in physical units (`gaussian_sigma_um`), while isolating the transmitted-light channel (`Ch1`) and checking for detector saturation (`qc_saturated`) and empty/aborted black frames (`qc_black_frames`).
* **Pre-Bleach Nuclear, Endogenous Foci & Background Segmentation (`segmentation.py`)** — Segments nuclei on pre-irradiation `Ch0` frames without DAPI (Li/Otsu + hole filling + EDT Watershed + area filtering in $\mu\text{m}^2$, or optional Cellpose), masks pre-existing endogenous foci (e.g., G1 53BP1-NB) per nucleus via median + MAD, builds a conservative dilated background mask (`bg_dilation_um`), maps laser ROIs to nuclei, and identifies un-irradiated control nuclei.
* **Experiment-Wide Cataloging (`focipy catalog`)** — Recursively scans `data/raw/` and compiles a master CSV manifest containing resolution, field of view ($\mu\text{m}$), pixel scale, frame intervals, PMT detector gain ($\text{V}$), pinhole ($\text{Airy}$), zoom, emission bands, and irradiated cell counts.
* **Interactive Microscopy Viewer (`focipy view`)** — Opens timelapse series in **Napari** with a channel-synchronized **Series Gallery** thumbnail dock, live HUD, physical scale bar in $\mu\text{m}/\text{nm}$, green laser crosshairs (`+`), circular ROI overlays, `--grid` multi-series comparison, and `--segment` mask inspection (or falls back to an interactive **Matplotlib** slider viewer).
* **Reproducible Configuration & Audit Trail** — Centralized dataclass configuration in physical units (`µm` / `µm²`) backed by YAML (`config/default_config.yaml`) and SHA-256 file hashing.

## Installation

```bash
# 1. Clone the repository
git clone https://github.com/stanuch/FociPy.git
cd FociPy

# 2. Create and activate the Conda environment (includes Napari & scientific stack)
conda env create -f environment.yml
conda activate focipy

# 3. Verify installation
focipy help
pytest -v
```

## Quick Start & CLI Usage

FociPy provides a command-line interface accessible via `focipy` (or `python -m focipy`):

### 1. Built-in Terminal Manual (`focipy help`)
```bash
focipy help
```

### 2. Inspect Series & Laser Coordinates in a `.lif` File (`focipy info`)
```bash
focipy info data/raw/XRCC1/2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif --timelapse-only
```
Example output:
```text
=== 2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif (18 series) ===
   Idx | Name                           | Shape (T,C,Y,X)   | Dur [s] | Pixel [µm] | Pre | Laser ROIs
--------------------------------------------------------------------------------------------------------
   3+4 | 12uJ_01_02/FRAP Series02       | (25,2,512,512)    |   291.6 | 0.0601     |   3 | ROI1(296,194), ROI2(360,268)
  9+10 | 12uJ_03/FRAP Series10          | (25,2,512,512)    |   291.3 | 0.0601     |   3 | ROI1(252,246)
 19+20 | 12uJ_05/FRAP Series18          | (25,2,512,512)    |   291.4 | 0.0601     |   3 | ROI1(279,231)
```

### 3. Interactive Visualization in Napari or Matplotlib (`focipy view`)
```bash
# Browse all timelapse series in one window (thumbnail gallery & '[' / ']' keys)
focipy view data/raw/XRCC1/2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif

# Overlay Stage 2 nuclear, endogenous foci, and background masks in Napari
focipy view data/raw/53BP1/2026-05-06/2026-05-06_HeLa_mCherry-53BP1_488nm_FRAP-2s.lif --segment

# Open on a specific series by index or experiment name, or compare in a grid
focipy view data/raw/XRCC1/2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif -s "12uJ_05"
focipy view data/raw/XRCC1/2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif -s 3 9 14 --grid

# Force the lightweight Matplotlib slider viewer
focipy view data/raw/53BP1/2026-05-06/2026-05-06_HeLa_mCherry-53BP1_488nm_FRAP-2s.lif -s 2 --backend matplotlib
```

### 4. Build a Full Dataset Manifest (`focipy catalog`)
```bash
# Scan all timelapse series in data/raw/ and export a CSV catalog
focipy catalog
focipy catalog data/raw --include-static -o data/processed/all_series_catalog.csv
```

## Experimental Context

| Parameter | Specification |
| :--- | :--- |
| **Cell line** | HeLa (human cervical carcinoma, transient transfection) |
| **Fluorescent markers** | **mRFP-XRCC1** (SSB repair), **mCherry-53BP1** (DSB repair) |
| **Microscope system** | Leica TCS SP5 / SP4 Confocal (LAS AF) |
| **Objective** | HCX PL APO $63\times / 1.40\text{ OIL}$ |
| **Damage induction** | Point microirradiation ($488\text{ nm}$ laser, dose–response $8\text{–}25\ \mu\text{J}$) |
| **Acquisition modes** | Multi-phase FRAP Wizard (`Pre` + `Pb1` + `Pb2`) & standard `xyt` / *Mark & Find* |
| **Data formats** | Leica Image File (`.lif`), `.tif` / `.ome.tif` |

## Repository Structure

```text
FociPy/
├── config/
│   └── default_config.yaml      # Default pipeline & optical parameters
├── data/
│   ├── raw/                     # Original .lif/.maf files (XRCC1/, 53BP1/, WWE/, controls_external/, calibration/)
│   └── processed/               # Generated CSV catalogs and extracted kinetics outputs
├── docs/
│   ├── CHANGELOG.md             # Version history
│   ├── DATA_INVENTORY.md        # Standardized raw microscopy dataset inventory
│   ├── METHODS.md               # Mathematical & algorithmic documentation
│   └── USAGE.md                 # Detailed user guide
├── scripts/
│   └── sorting.py               # Utility for organizing raw .lif/.maf files by protein & date
├── src/focipy/
│   ├── __init__.py              # Package version metadata
│   ├── __main__.py              # CLI entry point (focipy help / info / view / catalog)
│   ├── config.py                # Dataclass-based YAML configuration manager (physical µm units)
│   ├── io_utils.py              # Binary .lif XML parser, phase stitching & dataset cataloger
│   ├── preprocessing.py         # Dual-track RAW/AUX split, saturation & black-frame QC
│   ├── segmentation.py          # Pre-bleach nuclear, endogenous foci & background segmentation
│   └── visualization.py         # Interactive Napari (gallery, grid, --segment) & Matplotlib viewers
├── tests/
│   ├── test_config.py           # Configuration & physical unit conversion tests
│   ├── test_io_utils.py         # Synthetic & real-data .lif parser tests
│   ├── test_preprocessing.py    # RAW/AUX separation, saturation & black-frame QC tests
│   ├── test_segmentation.py     # Synthetic & real-data nuclear/endogenous/BG segmentation tests
│   └── test_visualization.py    # Viewer selector, gallery & headless rendering tests
├── environment.yml              # Conda environment specification
└── pyproject.toml               # Python package build, dependencies, pytest & Ruff config
```

## Testing & Code Quality

Run the test suite and linter from the project root:

```bash
# Run unit and integration tests
pytest -v

# Check code formatting and linting rules
ruff check src/ tests/
```

## Documentation

* [METHODS.md](docs/METHODS.md) — Image processing pipeline and mathematical models
* [USAGE.md](docs/USAGE.md) — User guide and CLI reference
* [DATA_INVENTORY.md](docs/DATA_INVENTORY.md) — Standardized raw dataset catalog and file descriptions
* [CHANGELOG.md](docs/CHANGELOG.md) — Version history and release notes

## License

[MIT](LICENSE) © 2026 Aleksander Stanuch

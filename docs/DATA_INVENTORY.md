# Raw Microscopy Data Inventory (`data/raw/`)

- **Last updated:** 2026-11-25
- **Total files:** 35 (33 Leica `.lif` files, 2 Leica `.maf` stage-position files; ~21 GB total)
- **Indexed timelapse series:** 296 (exported to `data/processed/raw_series_catalog.csv`)
- **Microscope:** Leica TCS SP5 (LAS AF), 8-bit acquisition

---

## Naming Convention

All files in `data/raw/` follow a uniform ASCII-only convention based on ISO 8601 dates and FAIR bioimaging guidelines:

```text
YYYY-MM-DD_<CellLine>_<Marker>_<LaserNm>_<ConditionOrDose>[_partNN].<ext>
```

- Fields are separated by underscores (`_`); compound values use hyphens (`-`).
- Files are grouped by protein/category and acquisition date (`data/raw/<Group>/<YYYY-MM-DD>/`).
- Raw files are treated as read-only and excluded from Git via `.gitignore`.

---

## External Datasets Overview (Colleague Archive)

Summary of the 9 `.lif` files imported from external lab archives and their relevance to the FociPy thesis scope:

| Priority | File Path (relative to `data/raw/`) | Original Filename | Relevance / Notes |
| :--- | :--- | :--- | :--- |
| **Primary** | `XRCC1/2022-12-09/2022-12-09_HeLa_XRCC1_488nm_normoxia-ring14.lif` | `221209_xrcc1_Exp_normoksja_pierscien_14.lif` | `XRCC1`, 488 nm (100%, 1400 ms pulse), normoxia. 5 complete FRAP series (22 ROIs), 17–32 min duration (87–147 frames). Suitable for full XRCC1 dissociation kinetics and scale-independence testing (240.3 nm/px). |
| **Secondary** | `WWE/2023-12-06/2023-12-06_HeLa_mCherry-WWE_488nm_dose-series_part01.lif`<br>`WWE/2023-12-07/2023-12-07_HeLa_mCherry-WWE_488nm_dose-series_part02.lif` | `231206_488_cherry-WWE_part1-004.lif`<br>`231207_488_cherry-WWE_part2-005.lif` | `mCherry-WWE` (PAR sensor, RNF146 WWE domain), 488 nm, 1024x1024 (60.1 nm/px), doses 0.5x–50x D90, up to 363–700 frames. Useful for testing pipeline generalizability across markers and 1024x1024 resolution. |
| **Secondary** | `WWE/2023-11-30/2023-11-30_HeLa_mCherry-WWE_405nm_dose-series.lif` | `231130_dawki_lasera_405_cherry-WWE-001.lif` | `mCherry-WWE`, 405 nm (1%), 1024x1024, 6 FRAP series (18 ROIs), doses 0.5x–50x D90. Optional 405 nm vs. 488 nm PAR kinetics comparison. |
| **Control** | `controls_external/H2A/2023-11-29/2023-11-29_HeLa_mCherry-H2A_405nm_dose-series.lif`<br>`controls_external/H2A/2023-12-07/2023-12-07_HeLa_mCherry-H2A_405nm_dose-series-supp-D25-D0p5.lif` | `231129_cherry_H2A_405nm_dawki-swiatla_-002.lif`<br>`231207_405_cherry-H2A_uzupelnienie-D25-D0-5.lif` | `mCherry-H2A` (histone, not a repair recruitment marker), 405 nm, 1024x1024. Produces localized photobleaching and chromatin decompaction rather than positive foci accumulation. Usable as a negative control for ROI tracking stability. |
| **Low** | `controls_external/D2/2023-11-30/2023-11-30_HeLa_mCherry-D2_405nm_dose-series.lif`<br>`controls_external/D2/2023-12-07/2023-12-07_HeLa_mCherry-D2_405nm_dose-series-supp-D0p5.lif` | `231130_dawki_lasera_405_cherry-D2.lif`<br>`231207_40_cherry-D2_uzupelnienie-D0-5.lif` | `mCherry-D2`, 405 nm, 1024x1024, 6 FRAP series (15 ROIs). Outside the primary 488 nm XRCC1/53BP1 scope; kept for optional testing. |
| **Exclude** | `controls_external/D2/2023-11-30/2023-11-30_HeLa_mCherry-D2_405nm_dose-series-pilot.lif` | `231130_dawki_lasera_405_cherry-D2-proby.lif` | Pilot recording (2 short series, 23–24 frames, ~2 min). Excluded from quantitative analysis. |

---

## Complete File Catalog

### `XRCC1/` (488 nm, 18 `.lif` files)

| File Path (relative to `data/raw/XRCC1/`) | Original Filename | Size | Series (complete/all) | ROIs | Resolution & Scale | Max Frames / Duration | Notes |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `2022-12-09/2022-12-09_HeLa_XRCC1_488nm_normoxia-ring14.lif` | `221209_xrcc1_Exp_normoksja_pierscien_14.lif` | 301 MB | 5 / 5 | 22 | 512x512 (240.3 nm/px) | 147 / 32.1 min | External archive; normoxia, 1400 ms pulse |
| `2026-01-15/2026-01-15_HeLa_mRFP-XRCC1_488nm_FRAP.lif` | `2026_01_15 HeLa mRFP-XRCC1.lif` | 13.7 MB | 1 / 1 | 1 | 256x256 (120.1 nm/px) | 45 / 6.2 min | Initial test recording |
| `2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_08uJ.lif` | `2026_02_26 HeLa mRFP-XRCC1 08uJ.lif` | 69.7 MB | 3 / 4 | 4 | 512x512 (60.1 nm/px) | 25 / 4.5 min | Dose-response: 8 uJ |
| `2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif` | `2026_02_26 HeLa mRFP-XRCC1 12uJ.lif` | 371 MB | 17 / 18 | 19 | 512x512 (60.1 nm/px) | 25 / 4.6 min | Dose-response: 12 uJ (integration test reference) |
| `2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_15uJ.lif` | `2026_02_26 HeLa mRFP-XRCC1 15uJ.lif` | 321 MB | 15 / 17 | 18 | 512x512 (60.1 nm/px) | 25 / 4.6 min | Dose-response: 15 uJ |
| `2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_20uJ.lif` | `2026_02_26 HeLa mRFP-XRCC1 20uJ.lif` | 355 MB | 15 / 18 | 17 | 512x512 (60.1 nm/px) | 25 / 4.5 min | Dose-response: 20 uJ |
| `2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_25uJ.lif` | `2026_02_26 HeLa mRFP-XRCC1 25uJ.lif` | 176 MB | 8 / 8 | 8 | 512x512 (60.1 nm/px) | 25 / 4.6 min | Dose-response: 25 uJ |
| `2026-02-27/2026-02-27_HeLa_mRFP-XRCC1_488nm_FRAP.lif` | `2026_02_27 HeLa mRFP-XRCC1.lif` | 249 MB | 12 / 12 | 13 | 512x512 (60.1 nm/px) | 25 / 4.6 min | FRAP replicate session |
| `2026-03-07/2026-03-07_HeLa_mRFP-XRCC1_488nm_FRAP_part01.lif` | `2026_03_07 HeLa mRFP-XRCC1.lif` | 468 MB | 14 / 17 | 40 | 512x512 (120.1 nm/px) | 63 / 7.0 min | Multi-ROI per FOV, zoom 4x, part 1 |
| `2026-03-07/2026-03-07_HeLa_mRFP-XRCC1_488nm_FRAP_part02.lif` | `2026_03_07 HeLa mRFP-XRCC1 cz2.lif` | 216 MB | 7 / 9 | 25 | 512x512 (120.1 nm/px) | 29 / 6.6 min | Part 2 |
| `2026-03-07/2026-03-07_HeLa_mRFP-XRCC1_488nm_FRAP_part03.lif` | `2026_03_07 HeLa mRFP-XRCC1 cz3.lif` | 311 MB | 10 / 11 | 42 | 512x512 (120.1 nm/px) | 45 / 8.1 min | Part 3 |
| `2026-03-18/2026-03-18_HeLa_mRFP-XRCC1_488nm_FRAP.lif` | `2026_03_18 HeLa mRFP-XRCC1.lif` | 311 MB | 22 / 24 | 30 | 512x512 (120.1 nm/px) | 29 / 6.6 min | FRAP and additional timelapse series |
| `2026-03-20/2026-03-20_HeLa_mRFP-XRCC1_488nm_FRAP_part01.lif` | `2026_03_20 HeLa mRFP-XRCC1.lif` | 320 MB | 11 / 11 | 26 | 512x512 (120.1 nm/px) | 43 / 10.3 min | Part 1 |
| `2026-03-20/2026-03-20_HeLa_mRFP-XRCC1_488nm_FRAP_part02.lif` | `2026_03_20 HeLa mRFP-XRCC1 cz2.lif` | 133 MB | 5 / 5 | 16 | 512x512 (120.1 nm/px) | 29 / 6.6 min | Part 2 |
| `2026-03-20/2026-03-20_HeLa_mRFP-XRCC1_488nm_FRAP_part03.lif` | `2026_03_20 HeLa mRFP-XRCC1 cz3.lif` | 339 MB | 14 / 14 | 34 | 512x512 (120.1 nm/px) | 29 / 6.6 min | Part 3 |
| `2026-03-20/2026-03-20_HeLa_mRFP-XRCC1_488nm_FRAP_part04.lif` | `2026_03_20 HeLa mRFP-XRCC1 cz4.lif` | 329 MB | 13 / 13 | 36 | 512x512 (120.1 nm/px) | 29 / 6.6 min | Part 4 |
| `2026-04-01/2026-04-01_HeLa_mRFP-XRCC1_488nm_FRAP_part01.lif` | `2026_04_01 HeLa mRFP-XRCC1.lif` | 277 MB | 11 / 11 | 21 | 512x512, 512x150 (120.1 nm/px) | 163 / 22.2 min | Part 1; includes strip scans (512x150) |
| `2026-04-01/2026-04-01_HeLa_mRFP-XRCC1_488nm_FRAP_part02.lif` | `2026_04_01 HeLa mRFP-XRCC1 cz2.lif` | 407 MB | 16 / 18 | 59 | 512x512, 512x256 (120.1 nm/px) | 29 / 6.7 min | Part 2 |

### `53BP1/` (488 nm, 5 `.lif` files, 2 `.maf` files)

| File Path (relative to `data/raw/53BP1/`) | Original Filename | Size | Series (complete/all) | ROIs | Resolution & Scale | Max Frames / Duration | Notes |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `2026-05-06/2026-05-06_HeLa_mCherry-53BP1_488nm_FRAP-2s.lif` | `20260506_mCH-53BP1 HeLa.lif` | 142 MB | 7 / 9 | 6 | 512x512 (120.1 nm/px) | 41 / 10.0 min | 2000 ms pulse; 6 FRAP series + 3 Mark & Find series |
| `2026-06-11/2026-06-11_HeLa_mCherry-53BP1_488nm_FRAP-1s.lif` | `20260611_HeLa_mCherry_53BP1_1sek.lif` | 150 MB | 7 / 7 | 4 | 512x512 (80.1–120.1 nm/px) | 46 / 21.0 min | 1000 ms pulse; two-phase FRAP (6 Pb1 + 40 Pb2 frames) |
| `2026-06-11/2026-06-11_HeLa_mCherry-53BP1_488nm_FRAP-Wizard.lif` | `20260611_HeLa_mCherry_53BP1_FRAP_Wizard.lif` | 129 MB | 5 / 5 | 10 | 512x512 (60.1–80.1 nm/px) | 46 / 21.0 min | 5 FRAP Wizard series (up to 4 ROIs per FOV) |
| `2026-06-11/2026-06-11_HeLa_mCherry-53BP1_488nm_MultiFOV.lif` | `20260611_HeLa_mCherry_53BP1_Wiele_pol_widzenia.lif` | 124 MB | 6 / 6 | 0 | 512x512 (60.1 nm/px) | 15 / 21.0 min | Standard `xyt` Mark & Find (`Pos001`–`Pos007`, no FRAP ROI metadata) |
| `2026-06-11/2026-06-11_HeLa_mCherry-53BP1_stage-positions.maf` | `Positions.maf` | 2.7 KB | — | — | XML | — | Stage XYZ coordinates for `MultiFOV` |
| `2026-06-12/2026-06-12_HeLa_mCherry-53BP1_488nm_FRAP.lif` | `20260612_HeLa_mCherry_53BP1.lif` | 47.8 MB | 1 / 1 | 1 | 512x512 (60.1 nm/px) | 31 / 13.4 min | 1 FRAP series + static reference images |
| `2026-06-12/2026-06-12_HeLa_mCherry-53BP1_stage-positions.maf` | `2020612_HeLa_positions.maf` | 2.2 KB | — | — | XML | — | Stage XYZ coordinates (2026-06-12) |

### `WWE/` (PAR Sensor, 3 `.lif` files)

| File Path (relative to `data/raw/WWE/`) | Original Filename | Size | Series (complete/all) | ROIs | Resolution & Scale | Max Frames / Duration | Notes |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `2023-11-30/2023-11-30_HeLa_mCherry-WWE_405nm_dose-series.lif` | `231130_dawki_lasera_405_cherry-WWE-001.lif` | 2.37 GB | 6 / 6 | 18 | 1024x1024 (60.1 nm/px) | 183 / 15.8 min | 405 nm (1%), doses 0.5x–50x D90 |
| `2023-12-06/2023-12-06_HeLa_mCherry-WWE_488nm_dose-series_part01.lif` | `231206_488_cherry-WWE_part1-004.lif` | 4.40 GB | 12 / 12 | 12 | 1024x1024 (60.1 nm/px) | 363 / 31.4 min | 488 nm (100%), doses 0.5x–10x D90 (4 FRAP + continuations) |
| `2023-12-07/2023-12-07_HeLa_mCherry-WWE_488nm_dose-series_part02.lif` | `231207_488_cherry-WWE_part2-005.lif` | 3.39 GB | 10 / 10 | 10 | 1024x1024 (60.1 nm/px) | 363 / 31.9 min | 488 nm (100%), doses 0.5x, 25x, 50x D90 (3 FRAP + continuations) |

### `controls_external/` (405 nm External Controls, 5 `.lif` files)

| File Path (relative to `data/raw/controls_external/`) | Original Filename | Size | Series (complete/all) | ROIs | Resolution & Scale | Max Frames / Duration | Notes |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `H2A/2023-11-29/2023-11-29_HeLa_mCherry-H2A_405nm_dose-series.lif` | `231129_cherry_H2A_405nm_dawki-swiatla_-002.lif` | 3.20 GB | 10 / 11 | 21 | 1024x1024 (60.1–80.1 nm/px) | 186 / 16.0 min | Histone H2A photobleaching/decompaction control, doses 5x–100x D90 |
| `H2A/2023-12-07/2023-12-07_HeLa_mCherry-H2A_405nm_dose-series-supp-D25-D0p5.lif` | `231207_405_cherry-H2A_uzupelnienie-D25-D0-5.lif` | 780 MB | 2 / 2 | 7 | 1024x1024 (60.1 nm/px) | 183 / 15.8 min | Supplemental H2A doses: 25x and 0.5x D90 |
| `D2/2023-11-30/2023-11-30_HeLa_mCherry-D2_405nm_dose-series.lif` | `231130_dawki_lasera_405_cherry-D2.lif` | 1.98 GB | 5 / 5 | 13 | 1024x1024 (60.1 nm/px) | 183 / 15.8 min | D2 construct, 405 nm, doses 1x–50x D90 |
| `D2/2023-12-07/2023-12-07_HeLa_mCherry-D2_405nm_dose-series-supp-D0p5.lif` | `231207_40_cherry-D2_uzupelnienie-D0-5.lif` | 390 MB | 1 / 1 | 2 | 1024x1024 (60.1 nm/px) | 183 / 15.7 min | Supplemental D2 dose: 0.5x D90 |
| `D2/2023-11-30/2023-11-30_HeLa_mCherry-D2_405nm_dose-series-pilot.lif` | `231130_dawki_lasera_405_cherry-D2-proby.lif` | 130 MB | 1 / 2 | 3 | 1024x1024 (60.1 nm/px) | 24 / 2.0 min | Short pilot recording; exclude from analysis |

### `calibration/` (Optical & Spectral Calibration, 2 `.lif` files)

| File Path (relative to `data/raw/calibration/`) | Original Filename | Size | Contents | Purpose |
| :--- | :--- | :---: | :--- | :--- |
| `2026-04-01_HeLa_mRFP-XRCC1_488nm_lambda-scan.lif` | `2026_04_01_Pomiary_lambda_mRFP_XRCC1.lif` | 109 MB | `xyλ` spectral scans (18–19 wavelength steps) + 3 FRAP series | Emission spectrum verification for `mRFP-XRCC1` |
| `2026-05-06_calibration_PSF-check_488-543nm.lif` | `PSF_Check_488_543_2026-05-06.lif` | 5.1 MB | `xyz` and `xzy` bead scans (488 nm / 543 nm) | Empirical PSF measurement (`FWHM_PSF`) |

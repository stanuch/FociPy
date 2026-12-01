"""Move new .lif/.maf files from the top of data/raw/ into <group>/<YYYY-MM-DD>/.

The group is derived from the file name (protein or calibration). Files
without a recognizable date go straight into the group folder.
"""

import re
import shutil
from pathlib import Path

RAW_DIR = Path(__file__).resolve().parent.parent / "data" / "raw"
DATE_PATTERN = re.compile(r"(20\d{2})[-_]?(\d{2})[-_]?(\d{2})")
RAW_SUFFIXES = {".lif", ".maf"}

# Checked in order; the first keyword found in the upper-cased file name wins.
# More specific names must come before shorter ones they contain (e.g. "H2A").
GROUP_KEYWORDS = (
    ("PSF", "calibration"),
    ("LAMBDA", "calibration"),
    ("53BP1", "53BP1"),
    ("XRCC1", "XRCC1"),
    ("WWE", "WWE"),
    ("H2A", "controls_external/H2A"),
    ("MCHERRY-D2", "controls_external/D2"),
)


def classify_group(filename: str) -> str:
    upper = filename.upper()
    for keyword, group in GROUP_KEYWORDS:
        if keyword in upper:
            return group
    return "other"


def extract_date_folder(filename: str) -> str | None:
    match = DATE_PATTERN.search(filename)
    if match is None:
        return None
    year, month, day = match.groups()
    return f"{year}-{month}-{day}"


def sort_raw_files(raw_dir: Path = RAW_DIR) -> None:
    if not raw_dir.is_dir():
        print(f"Directory not found: {raw_dir}")
        return

    for file_path in sorted(raw_dir.iterdir()):
        if not file_path.is_file() or file_path.suffix.lower() not in RAW_SUFFIXES:
            continue

        group = classify_group(file_path.name)
        date_folder = extract_date_folder(file_path.name)
        # Calibration files are few, so they are not split by date.
        if group == "calibration" or date_folder is None:
            dest_dir = raw_dir / group
        else:
            dest_dir = raw_dir / group / date_folder

        dest_dir.mkdir(parents=True, exist_ok=True)
        dest_path = dest_dir / file_path.name
        if dest_path.exists():
            print(f"Skipped (already exists): {dest_path.relative_to(raw_dir)}")
            continue
        shutil.move(str(file_path), str(dest_path))
        print(f"Moved: {file_path.name} -> {dest_path.relative_to(raw_dir)}")


if __name__ == "__main__":
    sort_raw_files()

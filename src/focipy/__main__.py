"""Command-line interface for FociPy."""

from __future__ import annotations

import argparse
from pathlib import Path

from focipy import __version__
from focipy.config import PipelineConfig
from focipy.io_utils import catalog_lif_files, default_catalog_output_path
from focipy.visualization import list_lif_series, view_lif_series

HELP_OVERVIEW = f"""\
FociPy v{__version__} — DNA repair protein recruitment kinetics at laser-damage sites

USAGE
  focipy <command> [options] [arguments]

COMMANDS
  info       Inspect series metadata, dimensions, and laser ROIs in a .lif file
  view       Launch interactive timelapse viewer (Napari or Matplotlib)
  catalog    Scan a directory of .lif files and export a metadata table (.csv)
  help       Show this help message or detailed help for a specific command

GLOBAL OPTIONS
  -h, --help                 Show this help message and exit
  -V, --version              Show program version and exit

COMMAND OPTIONS
  focipy info <file.lif>
    --timelapse-only         List only multi-frame timelapse series (T > 1)
    --include-snapshots      Include screenshot (Snapshot) series in the table
    --no-merge               Do not merge FRAP Series with FRAP Pb2/Pb3 phases

  focipy view <file.lif>
    -s, --series SERIES ...  One or more series indices/names (e.g. -s 3 9 14 or 3,9,14)
    --grid                   Display multiple selected series side-by-side in a grid
    --segment                Overlay nuclear, endogenous foci, and background masks
    --include-static         Include single-frame static images (T = 1) in browser
    -c, --config FILE        YAML config path (reads roi_radius_um, protein_channel)
    --backend BACKEND        Viewer backend: auto, napari, matplotlib [auto]
    --no-merge               Do not merge FRAP Series with FRAP Pb2/Pb3 phases

  focipy catalog [dir]
    -o, --output FILE        Output CSV path [data/processed/catalog_<target>.csv]
    --include-static         Include single-frame static images (T = 1)
    --no-merge               Keep FRAP Series and Pb2/Pb3 as separate rows

EXAMPLES
  # List merged FRAP series, frame counts, pixel sizes, and laser ROI coordinates
  focipy info data/raw/XRCC1/2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_25uJ.lif

  # Browse all timelapse series in one window (thumbnail gallery, '[' / ']' keys)
  focipy view data/raw/XRCC1/2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif

  # Compare multiple series side-by-side in a grid layout
  focipy view data/raw/XRCC1/2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif \\
      -s 3 9 14 --grid

  # Open directly on a specific series (with browser still available for Prev/Next)
  focipy view data/raw/XRCC1/2026-02-26/2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif \\
      -s "12uJ_05" --backend matplotlib

  # Generate a CSV inventory (auto-named per scanned directory/file)
  focipy catalog data/raw
  focipy catalog data/raw/XRCC1/2026-02-26

Run 'focipy help <command>' or 'focipy <command> --help' for command-specific options.\
"""


def _build_parser() -> tuple[
    argparse.ArgumentParser, dict[str, argparse.ArgumentParser]
]:
    fmt = argparse.RawDescriptionHelpFormatter
    parser = argparse.ArgumentParser(
        prog="focipy",
        description=(
            "FociPy — Automated kinetics analysis of DNA repair protein "
            "recruitment at laser-induced damage sites."
        ),
        formatter_class=fmt,
        add_help=False,
    )
    parser.add_argument(
        "-h", "--help", action="store_true", help="Show this help message and exit"
    )
    parser.add_argument(
        "-V",
        "--version",
        action="version",
        version=f"FociPy {__version__}",
        help="Show program version and exit",
    )

    subparsers = parser.add_subparsers(dest="command", metavar="<command>")

    # focipy help [command]
    help_parser = subparsers.add_parser(
        "help",
        help="Show general manual or detailed help for a command",
        description="Display usage manual or detailed options for a subcommand.",
        formatter_class=fmt,
    )
    help_parser.add_argument(
        "topic",
        nargs="?",
        choices=["info", "view", "catalog"],
        default=None,
        metavar="command",
        help="Command name to inspect (info, view, catalog)",
    )

    # focipy info <file.lif>
    info_parser = subparsers.add_parser(
        "info",
        help="Inspect series metadata, dimensions, and laser ROIs in a .lif file",
        description=(
            "Parse the XML header of a Leica .lif file and print a summary table\n"
            "of image series, dimensions (T, C, Y, X), duration, pixel size,\n"
            "pre-bleach frame count, and laser microirradiation target coordinates.\n"
            "Multi-phase FRAP acquisitions (FRAP Series + Pb2/Pb3) are merged."
        ),
        epilog=(
            "EXAMPLES\n"
            "  focipy info data/raw/XRCC1/2026-02-26/"
            "2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif\n"
            "  focipy info data/raw/53BP1/2026-05-06/"
            "2026-05-06_HeLa_mCherry-53BP1_488nm_FRAP-2s.lif --timelapse-only\n"
            "  focipy info data/raw/XRCC1/2026-02-26/"
            "2026-02-26_HeLa_mRFP-XRCC1_488nm_25uJ.lif --no-merge"
        ),
        formatter_class=fmt,
    )
    info_parser.add_argument(
        "path", type=Path, metavar="file.lif", help="Path to input Leica .lif file"
    )
    info_parser.add_argument(
        "--timelapse-only",
        action="store_true",
        help="List only multi-frame timelapse series (T > 1)",
    )
    info_parser.add_argument(
        "--include-snapshots",
        action="store_true",
        help="Include screenshot (Snapshot) series in the output table",
    )
    info_parser.add_argument(
        "--no-merge",
        action="store_true",
        help="Do not merge multi-phase FRAP Series and FRAP Pb2/Pb3 series",
    )

    # focipy view <file.lif>
    view_parser = subparsers.add_parser(
        "view",
        help="Launch interactive timelapse viewer (Napari or Matplotlib)",
        description=(
            "Load one or multiple timelapse series from a Leica .lif file and open an\n"
            "interactive viewer with laser target crosshairs (+) and physical ROI\n"
            "circles. Without -s, opens a series browser that keeps one series in\n"
            "memory at a time (thumbnail gallery, Prev/Next buttons, '[' / ']' keys).\n"
            "Use --grid to compare multiple series side-by-side."
        ),
        epilog=(
            "EXAMPLES\n"
            "  focipy view data/raw/XRCC1/2026-02-26/"
            "2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif\n"
            "  focipy view data/raw/XRCC1/2026-02-26/"
            "2026-02-26_HeLa_mRFP-XRCC1_488nm_12uJ.lif -s 3 9 14 --grid\n"
            "  focipy view data/raw/53BP1/2026-05-06/"
            "2026-05-06_HeLa_mCherry-53BP1_488nm_FRAP-2s.lif -s 2 --backend matplotlib"
        ),
        formatter_class=fmt,
    )
    view_parser.add_argument(
        "path", type=Path, metavar="file.lif", help="Path to input Leica .lif file"
    )
    view_parser.add_argument(
        "-s",
        "--series",
        nargs="+",
        default=None,
        metavar="SERIES",
        help=(
            "One or more series indices/names (e.g. -s 3, -s 3 9 14, or -s 3,9,14). "
            "Omit to browse all timelapse series in the file."
        ),
    )
    view_parser.add_argument(
        "--grid",
        action="store_true",
        help="Display multiple selected series side-by-side in a grid layout",
    )
    view_parser.add_argument(
        "--segment",
        action="store_true",
        help="Overlay Stage 2 nuclear, endogenous foci, and background masks (Napari)",
    )
    view_parser.add_argument(
        "--include-static",
        action="store_true",
        help="Include single-frame static images (T = 1) in the series browser",
    )
    view_parser.add_argument(
        "-c",
        "--config",
        type=Path,
        default=None,
        metavar="FILE",
        help="Path to YAML config file (reads roi_radius_um and protein_channel)",
    )
    view_parser.add_argument(
        "--backend",
        choices=["auto", "napari", "matplotlib"],
        default="auto",
        help="Visualization backend: auto, napari, or matplotlib (default: auto)",
    )
    view_parser.add_argument(
        "--no-merge",
        action="store_true",
        help="Do not merge multi-phase FRAP Series and FRAP Pb2/Pb3 series",
    )

    # focipy catalog [dir]
    cat_parser = subparsers.add_parser(
        "catalog",
        help="Scan a directory of .lif files and export a metadata table (.csv)",
        description=(
            "Recursively scan a directory of Leica .lif files, extract acquisition,\n"
            "optical, laser, detector, and ROI metadata from XML headers, and save\n"
            "a unified inventory table in CSV format."
        ),
        epilog=(
            "EXAMPLES\n"
            "  focipy catalog\n"
            "  focipy catalog data/raw/XRCC1\n"
            "  focipy catalog data/raw/XRCC1/2026-02-26\n"
            "  focipy catalog data/raw --include-static "
            "-o data/processed/all_series.csv"
        ),
        formatter_class=fmt,
    )
    cat_parser.add_argument(
        "root_dir",
        type=Path,
        nargs="?",
        default=Path("data/raw"),
        metavar="dir",
        help="Root directory (or single .lif file) to scan (default: data/raw)",
    )
    cat_parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        metavar="FILE",
        help=("Output CSV file path (default: data/processed/catalog_<target>.csv)"),
    )
    cat_parser.add_argument(
        "--include-static",
        action="store_true",
        help="Include single-frame static preview images (T = 1) in the catalog",
    )
    cat_parser.add_argument(
        "--no-merge",
        action="store_true",
        help="Keep FRAP Series and FRAP Pb2/Pb3 series as separate rows",
    )

    submap = {
        "info": info_parser,
        "view": view_parser,
        "catalog": cat_parser,
    }
    return parser, submap


def main() -> None:
    parser, subparser_map = _build_parser()
    args = parser.parse_args()

    if args.help or args.command is None:
        print(HELP_OVERVIEW)
        return

    if args.command == "help":
        if args.topic in subparser_map:
            subparser_map[args.topic].print_help()
        else:
            print(HELP_OVERVIEW)
    elif args.command == "info":
        list_lif_series(
            args.path,
            exclude_snapshots=not args.include_snapshots,
            only_timelapse=args.timelapse_only,
            merge_pb_series=not args.no_merge,
        )
    elif args.command == "view":
        cfg = PipelineConfig.from_yaml(args.config)
        view_lif_series(
            args.path,
            series=args.series,
            roi_radius_um=cfg.kinetics.roi_radius_um,
            backend=args.backend,
            merge_pb_series=not args.no_merge,
            grid=args.grid,
            include_static=args.include_static,
            protein_channel=cfg.protein_channel,
            show_segmentation=args.segment,
            config=cfg,
        )
    elif args.command == "catalog":
        out_path = (
            args.output
            if args.output is not None
            else default_catalog_output_path(
                args.root_dir, include_static=args.include_static
            )
        )
        df = catalog_lif_files(
            args.root_dir,
            output_csv=out_path,
            only_timelapse=not args.include_static,
            merge_pb_series=not args.no_merge,
        )
        n_files = df["file_name"].nunique() if not df.empty else 0
        print(
            f"Catalog exported: {len(df)} series across {n_files} .lif files "
            f"-> {out_path}"
        )


if __name__ == "__main__":
    main()

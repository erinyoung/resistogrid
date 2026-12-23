import argparse
import logging
import sys
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import List, Optional

from resistogrid.converter import convert_files
from resistogrid.update_db import update_db

logger = logging.getLogger(__name__)


def get_version() -> str:
    """Fetch package version from installed metadata or pyproject.toml fallback."""
    try:
        return version("resistogrid")
    except PackageNotFoundError:
        pass

    pyproject_path = Path(__file__).resolve().parents[2] / "pyproject.toml"
    if pyproject_path.is_file():
        if sys.version_info >= (3, 11):
            import tomllib
        else:
            try:
                import tomli as tomllib
            except ImportError:
                return "0.1.0-dev"

        try:
            with open(pyproject_path, "rb") as f:
                data = tomllib.load(f)
                return data.get("project", {}).get("version", "0.1.0-dev")
        except Exception:
            pass

    return "0.1.0-dev"


__version__ = get_version()

PD_GENOTYPE_CHOICES = ("amr", "amr-core", "virulence", "stress", "all")
PD_MATCH_CHOICES = (
    "COMPLETE",
    "POINT",
    "HMM",
    "PARTIAL",
    "PARTIAL_END_OF_CONTIG",
    "INTERNAL_STOP",
    "MISTRANSLATION",
)


def configure_logging(quiet: bool = False, debug: bool = False) -> None:
    """Configure package-wide logging output to stderr."""
    if debug:
        level = logging.DEBUG
        fmt = "%(asctime)s [%(levelname)s] %(name)s: %(message)s"
    elif quiet:
        level = logging.WARNING
        fmt = "%(levelname)s: %(message)s"
    else:
        level = logging.INFO
        fmt = "%(levelname)s: %(message)s"

    logging.basicConfig(
        level=level,
        format=fmt,
        datefmt="%H:%M:%S",
        stream=sys.stderr,
        force=True,
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="resistogrid",
        description=(
            "Pivot NCBI AMRFinder/AMRFinderPlus and Pathogen Detection outputs "
            "into tidy sample x gene matrices."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    # Package Version & Logging Verbosity
    parser.add_argument(
        "-v",
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
        help="Show program's version number and exit.",
    )
    verbosity = parser.add_mutually_exclusive_group()
    verbosity.add_argument(
        "-q",
        "--quiet",
        action="store_true",
        default=False,
        help="Suppress informational messages (only show warnings and errors).",
    )
    verbosity.add_argument(
        "-d",
        "--debug",
        action="store_true",
        default=False,
        help="Enable verbose debug logging.",
    )

    # Database Update Command
    parser.add_argument(
        "-u",
        "--update-db",
        nargs="?",
        const=Path("DEFAULT"),
        type=Path,
        default=None,
        metavar="DIR",
        help=(
            "Download and optimize the latest NCBI gene family key. "
            "If DIR is omitted, saves to package data (src/resistogrid/data). "
            "If DIR is provided, saves ncbi_hierarchy.csv to that directory."
        ),
    )

    # Input / Output Options
    io_group = parser.add_argument_group("Input/Output Options")
    io_group.add_argument(
        "-f",
        "--files",
        nargs="+",
        type=Path,
        required=False,
        help="One or more AMRFinder/AMRFinderPlus or Pathogen Detection TSV/CSV files or directories.",
    )
    io_group.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path("resistogrid_matrix.tsv"),
        help="Path for the output pivoted matrix TSV file.",
    )
    io_group.add_argument(
        "--sankey-out",
        type=Path,
        default=None,
        help="Optional path to output a 3-column TSV (Sample, Family, Gene) for Sankey diagrams.",
    )
    io_group.add_argument(
        "-k",
        "--key-file",
        type=Path,
        default=None,
        help="Optional path to a custom ncbi_hierarchy.csv file instead of package defaults.",
    )

    # Matrix Value Options
    matrix_group = parser.add_argument_group("Matrix Value Options")
    matrix_group.add_argument(
        "-m",
        "--matrix-value",
        choices=["detected", "binary", "identity", "coverage", "count"],
        default="detected",
        help=(
            "Value type to populate in matrix cells: 'detected' ('Detected'/'Not Detected'), "
            "'binary' (1/0), 'identity' (%% identity, AMRFinder only), "
            "'coverage' (%% coverage, AMRFinder only), or 'count' (hit count)."
        ),
    )

    # Shared Filtering Options
    filter_shared = parser.add_argument_group("Shared Filtering Options")
    filter_shared.add_argument(
        "-g",
        "--gene-filter",
        nargs="+",
        type=str,
        default=None,
        help="Filter results by matching one or more substrings in Gene/Element Symbol or Name (case-insensitive).",
    )

    filter_shared.add_argument(
        "-r",
        "--add-hierarchy",
        action="store_true",
        default=False,
        help="Add gene family hierarchy columns to the output matrix (requires ncbi_hierarchy.csv).",
    )
    filter_shared.add_argument(
        "--hierarchy-counts",
        action="store_true",
        default=False,
        help="Also include <family>_count columns when --add-hierarchy is enabled.",
    )

    # Filtering Options for AMRFinder / AMRFinderPlus
    filter_amrfinder = parser.add_argument_group(
        "Filtering Options for AMRFinder Results"
    )
    filter_amrfinder.add_argument(
        "--element-type",
        nargs="+",
        type=str,
        default=None,
        help="Filter by Element Type or Subtype (e.g., AMR, VIRULENCE, STRESS, POINT, BIOCIDE).",
    )
    filter_amrfinder.add_argument(
        "-s",
        "--scope",
        choices=["core", "plus"],
        default=None,
        help="Filter AMRFinder results by database scope ('core' or 'plus').",
    )
    filter_amrfinder.add_argument(
        "--method",
        nargs="+",
        type=str,
        default=None,
        help="Filter by identification method (e.g., BLASTX, EXACTX, PARTIALX, PARTIAL_CONTIG_ENDX, ALLELEX, POINTX).",
    )
    filter_amrfinder.add_argument(
        "--min-target-len",
        type=int,
        default=None,
        help="Filter by minimum required Target length.",
    )
    filter_amrfinder.add_argument(
        "--min-ref-len",
        type=int,
        default=None,
        help="Filter by minimum required Reference sequence length.",
    )
    filter_amrfinder.add_argument(
        "--min-cov",
        type=float,
        default=None,
        help="Filter by minimum required %% Coverage of reference sequence (0.0 - 100.0).",
    )
    filter_amrfinder.add_argument(
        "--min-ident",
        type=float,
        default=None,
        help="Filter by minimum required %% Identity to reference sequence (0.0 - 100.0).",
    )
    filter_amrfinder.add_argument(
        "--min-aln-len",
        type=int,
        default=None,
        help="Filter by minimum required Alignment length.",
    )

    # TODO : allow matrix of only heirarchy
    # TODO : add support for abricate

    # Pathogen Detection Filtering & Parsing Options
    filter_pd = parser.add_argument_group("Pathogen Detection Filtering Options")
    filter_pd.add_argument(
        "-p",
        "--pd-genotypes",
        nargs="+",
        choices=PD_GENOTYPE_CHOICES,
        default=["amr"],
        help=(
            "Which Pathogen Detection genotype column(s) to include: "
            "'amr' (AMR genotypes), 'amr-core' (AMR genotypes core), "
            "'virulence' (Virulence genotypes), 'stress' (Stress genotypes), "
            "or 'all' (amr + virulence + stress)."
        ),
    )
    filter_pd.add_argument(
        "--pd-match-types",
        nargs="+",
        type=str.upper,
        choices=PD_MATCH_CHOICES,
        default=None,
        help="Only include Pathogen Detection hits with these match types (e.g., COMPLETE POINT HMM).",
    )
    filter_pd.add_argument(
        "--pd-id-col",
        type=str,
        default=None,
        help=(
            "Column to use as Sample ID in Pathogen Detection files "
            "(e.g., 'BioSample', 'Assembly', 'Isolate', 'Strain', 'Isolate identifiers'). "
            "Defaults to automatic fallback if omitted."
        ),
    )

    return parser


def main(args: Optional[List[str]] = None) -> None:
    parser = build_parser()
    parsed_args = parser.parse_args(args)
    configure_logging(quiet=parsed_args.quiet, debug=parsed_args.debug)

    if parsed_args.update_db is not None:
        target_dir = (
            None if parsed_args.update_db == Path("DEFAULT") else parsed_args.update_db
        )
        try:
            update_db(target_dir=target_dir)
        except Exception:
            if parsed_args.debug:
                logger.exception("Traceback for database update failure:")
            sys.exit(1)
        sys.exit(0)

    if not parsed_args.files:
        parser.error(
            "The following arguments are required: -f/--files (unless running --update-db)"
        )

    try:
        convert_files(
            files=parsed_args.files,
            parsed_args=parsed_args,
        )
        logger.info("Success! Pivoted matrix written to: %s", parsed_args.output)
    except (FileNotFoundError, ValueError) as e:
        logger.error("%s", e)
        if parsed_args.debug:
            logger.exception("Traceback:")
        sys.exit(1)
    except Exception as e:
        logger.error("Execution failed: %s", e)
        if parsed_args.debug:
            logger.exception("Traceback:")
        sys.exit(1)


if __name__ == "__main__":
    main()

# TODO : family genes to the front of matrix
# TODO : add option for sankey graph filename
# TODO : update deps to include matplotlib
# TODO : redo tests (include sankey stuff)

"""Command-line interface for IRCA."""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path
from typing import List, Optional, Sequence, Tuple

from . import __version__
from .config import Settings
from .errors import IRCAError, InputError, SetupError
from .execution import resolve_orca, resolve_orca_2mkl
from .input_parser import parse_input
from .jobs import prepare_jobs_dir
from .mapping import map_frames, ts_frame_index
from .multiwfn import MultiwfnRunner, resolve_multiwfn
from .orca_output import parse_orca_irc
from .pipeline import IRCAPipeline, sanitize_name
from .report import ReportWriter
from .trajectory import read_xyz_frames
from .validation import resolve_fragments, validate_outputs


def _candidate_dirs(input_path: Path) -> List[Path]:
    directories = [Path.cwd(), input_path.parent]
    unique: List[Path] = []
    for directory in directories:
        resolved = directory.resolve()
        if resolved not in unique:
            unique.append(resolved)
    return unique


def _resolve_data_file(value: str, input_path: Path, description: str) -> Path:
    candidate = Path(value).expanduser()
    if candidate.is_absolute():
        if candidate.is_file():
            return candidate.resolve()
        raise InputError(f"{description} '{candidate}' does not exist.")
    for directory in _candidate_dirs(input_path):
        path = directory / candidate
        if path.is_file():
            return path.resolve()
    raise InputError(
        f"{description} '{value}' was not found in the current directory or "
        f"next to the input file."
    )


def _looks_like_orca_irc(path: Path) -> bool:
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return False
    upper = text.upper()
    return (
        "ORCA" in upper
        and "TOTAL CHARGE" in upper
        and (
            "IRC PATH SUMMARY" in upper
            or "INTRINSIC REACTION COORDINATE" in upper
        )
    )


def _discover_irc(input_path: Path) -> Path:
    modes = ["*_IRC.out", "*IRC*.out", "*.out"]
    for mode in modes:
        found: List[Path] = []
        for directory in _candidate_dirs(input_path):
            found.extend(
                sorted(path for path in directory.glob(mode) if path.is_file())
            )
        found = sorted({path.resolve() for path in found})
        found = [path for path in found if _looks_like_orca_irc(path)]
        if len(found) == 1:
            return found[0]
        if len(found) > 1:
            names = ", ".join(path.name for path in found)
            raise InputError(
                "Several ORCA IRC output files were found "
                f"({names}); pass the desired file explicitly as the second "
                "command-line argument or with 'irc_output' in the input file."
            )
    raise InputError(
        "No ORCA IRC output file was found. Pass it as the second command-line "
        "argument or set 'irc_output' in the input file."
    )


def _discover_trajectory(input_path: Path) -> Path:
    modes = ["*_IRC_Full_trj.xyz", "*trj*.xyz", "*.xyz"]
    for mode in modes:
        found: List[Path] = []
        for directory in _candidate_dirs(input_path):
            found.extend(
                sorted(path for path in directory.glob(mode) if path.is_file())
            )
        found = sorted({path.resolve() for path in found})
        if len(found) == 1:
            return found[0]
        if len(found) > 1:
            names = ", ".join(path.name for path in found)
            raise InputError(
                "Several XYZ trajectory files were found "
                f"({names}); pass the desired file explicitly as the third "
                "command-line argument or with 'traj_xyz' in the input file."
            )
    raise InputError(
        "No XYZ trajectory file was found. Pass it as the third command-line "
        "argument or set 'traj_xyz' in the input file."
    )


def _resolve_structure_files(
    args: argparse.Namespace, settings: Settings
) -> Tuple[Path, Path]:
    irc_value = args.irc_output or settings.irc_output
    traj_value = args.trajectory or settings.trajectory

    if irc_value:
        irc_path = _resolve_data_file(
            irc_value, settings.input_path, "ORCA IRC output"
        )
    else:
        irc_path = _discover_irc(settings.input_path)

    if traj_value:
        traj_path = _resolve_data_file(
            traj_value, settings.input_path, "XYZ trajectory"
        )
    else:
        traj_path = _discover_trajectory(settings.input_path)
    return irc_path, traj_path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="irca",
        description=(
            "IRCA: distortion/interaction analysis (DIAS) and population "
            "analysis along an ORCA IRC trajectory."
        ),
    )
    parser.add_argument("input", help="IRCA input file.")
    parser.add_argument(
        "irc_output",
        nargs="?",
        help="ORCA IRC output file (optional if discoverable).",
    )
    parser.add_argument(
        "trajectory",
        nargs="?",
        help="ORCA full IRC trajectory XYZ file (optional if discoverable).",
    )
    parser.add_argument(
        "--jobs-dir",
        default="JOBS",
        help="Directory for ORCA input/output files (default: JOBS).",
    )
    parser.add_argument(
        "--report",
        default=None,
        help="Report file path (default: <task_name>_IRCA.out).",
    )
    parser.add_argument(
        "--keep-intermediates",
        action="store_true",
        help="Keep ORCA scratch files (.gbw, .tmp, ...) after successful jobs.",
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"IRCA {__version__}",
    )
    return parser


def _run(args: argparse.Namespace) -> int:
    input_path = Path(args.input).expanduser().resolve()
    if not input_path.is_file():
        raise InputError(f"Input file '{input_path}' does not exist.")

    settings = parse_input(input_path)
    settings.keep_intermediates = args.keep_intermediates
    settings.irc_path, settings.traj_path = _resolve_structure_files(args, settings)

    irc = parse_orca_irc(settings.irc_path)
    frames = read_xyz_frames(settings.traj_path)
    natoms = frames[0].natoms
    if irc.natoms is not None and irc.natoms != natoms:
        raise InputError(
            f"The ORCA output reports {irc.natoms} atoms, but the trajectory "
            f"contains {natoms} atoms."
        )

    settings.charge = irc.charge
    settings.mult = irc.mult
    settings.natoms = natoms
    if not settings.task_name.strip():
        settings.task_name = settings.irc_path.stem

    resolve_fragments(settings, natoms)
    validate_outputs(settings, natoms)
    if not settings.outputs and not settings.dias:
        raise InputError(
            "No 'output' requests were defined and dias is false, so there is "
            "nothing to compute."
        )

    mapping, mapping_warnings = map_frames(frames, irc.points)
    settings.warnings.extend(mapping_warnings)
    ts_index = ts_frame_index(frames, mapping)

    # Validate external programs before creating the JOBS directory.
    resolve_orca(settings.orca_path)
    if any(request.needs_multiwfn for request in settings.outputs):
        if not settings.multiwfn_path:
            raise InputError(
                "A CM5/ADCH/RESP population analysis or Mayer bond order was "
                "requested, but Multiwfn_path is not set."
            )
        if resolve_orca_2mkl(settings.orca_path, settings.orca_2mkl_path) is None:
            raise SetupError(
                "orca_2mkl could not be found next to ORCA. Set "
                "orca_2mkl_path explicitly if it is installed elsewhere."
            )
        resolve_multiwfn(settings.multiwfn_path)

    jobs_dir = prepare_jobs_dir(Path(args.jobs_dir).expanduser().resolve())

    multiwfn = None
    if any(request.needs_multiwfn for request in settings.outputs):
        multiwfn = MultiwfnRunner(settings.multiwfn_path, jobs_dir / "multiwfn")

    report_path = (
        Path(args.report).expanduser().resolve()
        if args.report
        else Path.cwd() / f"{sanitize_name(settings.task_name)}_IRCA.out"
    )

    def log(message: str) -> None:
        print(message, flush=True)

    log(f"IRCA {__version__}")
    log(f"IRCA input      : {input_path}")
    log(f"ORCA IRC output : {settings.irc_path}")
    log(f"Trajectory      : {settings.traj_path}")
    log(f"Frames          : {len(frames)}")
    log(f"Complex charge  : {settings.charge}, multiplicity {settings.mult}")
    for warning in settings.warnings:
        log(f"WARNING: {warning}")

    started = time.time()
    with ReportWriter(report_path) as report:
        pipeline = IRCAPipeline(
            settings=settings,
            irc=irc,
            frames=frames,
            mapping=mapping,
            ts_index=ts_index,
            job_dir=jobs_dir,
            report=report,
            multiwfn=multiwfn,
            log=log,
        )
        pipeline.run()

    log(f"Finished in {time.time() - started:.1f} s.")
    log(f"Report written to: {report_path}")
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return _run(args)
    except IRCAError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("\nInterrupted by user.", file=sys.stderr)
        return 130

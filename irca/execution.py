"""External program discovery and execution."""

from __future__ import annotations

import os
import shutil
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Sequence

from .errors import SetupError
from .orca_output import normal_termination


@dataclass
class JobResult:
    success: bool
    returncode: Optional[int]
    output_path: Path
    message: str = ""
    duration: float = 0.0


def split_command(command: str) -> List[str]:
    """Split a command string, preserving Windows backslashes and quotes."""
    tokens: List[str] = []
    current: List[str] = []
    quote: Optional[str] = None
    for char in command:
        if quote is not None:
            if char == quote:
                quote = None
            else:
                current.append(char)
        elif char in {'"', "'"}:
            quote = char
        elif char.isspace():
            if current:
                tokens.append("".join(current))
                current = []
        else:
            current.append(char)
    if current:
        tokens.append("".join(current))
    if not tokens:
        raise SetupError("An external program path/command is empty.")
    return tokens


def _candidates(directory: Path, name: str) -> List[Path]:
    names = [name]
    if os.name == "nt":
        names.extend([name + ".exe", name + ".bat", name + ".cmd"])
    return [directory / candidate for candidate in names]


def resolve_tool(
    path: str,
    default_name: str,
    description: str,
    extra_candidates: Sequence[str] = (),
) -> List[str]:
    """Resolve a tool path/directory/command to an argv list.

    Accepted forms:

    * ``/opt/orca6``      -> ``/opt/orca6/orca``
    * ``/opt/orca6/orca`` -> the executable itself
    * ``orca``            -> ``shutil.which('orca')``
    * ``mpirun -np 4 orca`` -> a command string
    """
    if not path or not path.strip():
        raise SetupError(f"{description} is not configured.")

    expanded = os.path.expandvars(os.path.expanduser(path.strip()))
    candidate = Path(expanded)
    if candidate.is_dir():
        names = [default_name, *extra_candidates]
        for name in names:
            for item in _candidates(candidate, name):
                if item.is_file():
                    return [str(item)]
        raise SetupError(
            f"{description} directory '{candidate}' does not contain "
            f"'{default_name}'."
        )
    if candidate.is_file():
        return [str(candidate)]

    found = shutil.which(expanded)
    if found:
        return [found]

    tokens = split_command(expanded)
    first = Path(tokens[0])
    if first.is_dir():
        for item in _candidates(first, default_name):
            if item.is_file():
                return [str(item)] + tokens[1:]
    if not first.is_file() and shutil.which(tokens[0]) is None:
        raise SetupError(
            f"{description}: cannot find executable '{tokens[0]}'."
        )
    # Assume the user supplied a full command line (possibly with mpirun).
    return tokens


def resolve_orca(path: str) -> List[str]:
    return resolve_tool(path, "orca", "ORCA executable")


def resolve_orca_2mkl(orca_path: str, explicit_path: str = "") -> Optional[List[str]]:
    """Find ``orca_2mkl`` next to ORCA, or on PATH."""
    if explicit_path:
        return resolve_tool(explicit_path, "orca_2mkl", "orca_2mkl executable")

    try:
        orca_command = resolve_orca(orca_path)
    except SetupError:
        return None
    orca_executable = Path(orca_command[0])
    if orca_executable.is_file():
        directory = orca_executable.parent
        for item in _candidates(directory, "orca_2mkl"):
            if item.is_file():
                return [str(item)]
    found = shutil.which("orca_2mkl")
    return [found] if found else None


def _tail(text: str, lines: int = 8) -> str:
    interesting = [
        line
        for line in text.splitlines()
        if line.strip()
        and (
            "error" in line.lower()
            or "abort" in line.lower()
            or "not converged" in line.lower()
        )
    ]
    if interesting:
        return " | ".join(interesting[-3:])
    return " | ".join(text.splitlines()[-lines:])


def run_orca(
    command: Sequence[str],
    input_path: Path,
    output_path: Path,
    env: Optional[dict] = None,
) -> JobResult:
    """Run one ORCA input and redirect its stdout to ``output_path``."""
    start = time.time()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    try:
        with output_path.open("w", encoding="utf-8", errors="replace") as handle:
            completed = subprocess.run(
                [*command, input_path.name],
                cwd=str(input_path.parent),
                stdout=handle,
                stderr=subprocess.STDOUT,
                env=env,
            )
    except OSError as exc:
        return JobResult(
            success=False,
            returncode=None,
            output_path=output_path,
            message=f"Could not start ORCA: {exc}",
            duration=time.time() - start,
        )

    text = output_path.read_text(encoding="utf-8", errors="replace")
    success = completed.returncode == 0 and normal_termination(text)
    if success:
        message = "OK"
    elif completed.returncode != 0:
        message = f"ORCA exited with code {completed.returncode}: {_tail(text)}"
    else:
        message = f"ORCA did not terminate normally: {_tail(text)}"
    return JobResult(
        success=success,
        returncode=completed.returncode,
        output_path=output_path,
        message=message,
        duration=time.time() - start,
    )


def run_orca_2mkl(
    command: Sequence[str],
    base_name: str,
    cwd: Path,
    log_path: Path,
) -> JobResult:
    """Run ``orca_2mkl base -molden`` in ``cwd``."""
    start = time.time()
    try:
        with log_path.open("w", encoding="utf-8", errors="replace") as handle:
            completed = subprocess.run(
                [*command, base_name, "-molden"],
                cwd=str(cwd),
                stdout=handle,
                stderr=subprocess.STDOUT,
            )
    except OSError as exc:
        return JobResult(
            success=False,
            returncode=None,
            output_path=log_path,
            message=f"Could not start orca_2mkl: {exc}",
            duration=time.time() - start,
        )
    text = log_path.read_text(encoding="utf-8", errors="replace")
    success = completed.returncode == 0 and "done" in text.lower()
    return JobResult(
        success=success,
        returncode=completed.returncode,
        output_path=log_path,
        message="OK" if success else _tail(text),
        duration=time.time() - start,
    )


_AUXILIARY_SUFFIXES = (
    ".tmp",
    ".gbw",
    ".densities",
    ".densitiesinfo",
    ".property.txt",
    ".bibtex",
    ".opt",
    ".hess",
    ".vpot",
    ".engrad",
    ".scfr",
    ".uno",
    ".qro",
    ".cpcm",
    ".cpcm_corr",
    ".smd",
    ".smd.out",
)


def cleanup_orca_aux(job_dir: Path, base_name: str) -> None:
    """Remove ORCA scratch/auxiliary files for one successful job.

    ``.inp`` and ``.out`` are always kept.  Failed jobs are never cleaned by
    the pipeline, so their intermediate files remain available for debugging.
    """
    for path in job_dir.glob(base_name + ".*"):
        if not path.is_file():
            continue
        if path.name in {base_name + ".inp", base_name + ".out"}:
            continue
        if path.name.endswith(_AUXILIARY_SUFFIXES):
            try:
                path.unlink()
            except OSError:
                pass

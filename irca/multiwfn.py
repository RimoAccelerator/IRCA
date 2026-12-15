"""Multiwfn interface for CM5/ADCH/RESP charges and Mayer bond orders.

ORCA is used for Mulliken and Hirshfeld charges.  For the other charge
schemes and for Mayer bond orders IRCA converts the ORCA ``.gbw`` file to a
Molden file with ``orca_2mkl`` and lets Multiwfn perform the analysis in text
mode.
"""

from __future__ import annotations

import math
import os
import re
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

from .errors import InputError, SetupError
from .execution import resolve_tool

_ANSI = re.compile(r"\x1b\[[0-9;]*[A-Za-z]")
_FINAL_ATOM = re.compile(
    r"^\s*Atom\s+(\d+)\(([^)]*)\)\s*:\s*"
    r"(-?\d+\.\d+(?:[Ee][+-]?\d+)?)\s*$"
)
_CENTER_ATOM = re.compile(
    r"^\s*(\d+)\(([^)]*)\)\s+"
    r"(-?\d+\.\d+(?:[Ee][+-]?\d+)?)\s*$"
)

# Menu path in Multiwfn: 7 (population analysis) -> method -> optional choice;
# Mayer bond order: 9 (bond order analysis) -> 1 (Mayer).
_METHOD_MENU = {
    "cm5": ["7", "16", "1"],
    "adch": ["7", "11", "1"],
    "resp": ["7", "18", "1"],
    "mayer": ["9", "1"],
}
# Responses after the calculation:
# - charges: decline .chg output, return through menus;
# - Mayer: write bndmat.txt, return from bond-order menu, quit.
_POST_MENU = {
    "cm5": ["n", "0", "q"],
    "adch": ["n", "0", "q"],
    "resp": ["n", "0", "0", "q"],
    "mayer": ["y", "0", "q"],
}


@dataclass
class MultiwfnResult:
    success: bool
    charges: Optional[List[float]]
    log_path: Path
    message: str = ""
    duration: float = 0.0
    bond_order_matrix: Optional[List[List[float]]] = None


def resolve_multiwfn(path: str) -> List[str]:
    return resolve_tool(
        path,
        "Multiwfn_noGUI",
        "Multiwfn executable",
        extra_candidates=("Multiwfn", "multiwfn"),
    )


def convert_orca_molden(src: Path, dest: Path) -> None:
    """Convert ORCA's ``[Atoms] AU`` Molden coordinates to Angstrom.

    Multiwfn (at least the versions tested with IRCA) interprets ORCA's
    ``AU`` Molden header incorrectly and obtains a zero real-space density.
    Converting the header and the coordinates explicitly makes Hirshfeld,
    CM5 and ADCH analyses reliable.
    """
    try:
        lines = src.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError as exc:
        raise InputError(f"Cannot read Molden file '{src}': {exc}") from exc

    output: List[str] = []
    in_atoms = False
    convert_block = False
    found_atoms = False
    for line in lines:
        stripped = line.strip()
        if stripped.lower().startswith("[atoms]"):
            unit = stripped.split("]", 1)[1].strip().lower()
            found_atoms = True
            in_atoms = True
            if unit in {"au", "a.u.", "bohr"}:
                output.append("[Atoms] Angs")
                convert_block = True
            elif unit in {"angs", "ang", "angstrom", "angstroms"}:
                output.append(line)
                convert_block = False
            else:
                raise InputError(f"Unsupported Molden atom unit in '{src}': {unit}")
            continue

        if in_atoms and stripped.startswith("["):
            in_atoms = False

        if in_atoms and stripped:
            if not convert_block:
                output.append(line)
                continue
            fields = line.split()
            if len(fields) < 6:
                raise InputError(
                    f"Malformed [Atoms] line in Molden file '{src}': {line}"
                )
            try:
                xyz = [
                    float(
                        fields[i].replace("D", "E").replace("d", "e")
                    )
                    * 0.529177210903
                    for i in (3, 4, 5)
                ]
            except ValueError as exc:
                raise InputError(
                    f"Malformed [Atoms] coordinates in '{src}': {line}"
                ) from exc
            output.append(
                f"{fields[0]:<4s}{fields[1]:>6s}{fields[2]:>6s}"
                f"{xyz[0]:>18.10f}{xyz[1]:>18.10f}{xyz[2]:>18.10f}"
            )
            continue

        output.append(line)

    if not found_atoms:
        raise InputError(f"No [Atoms] block found in Molden file '{src}'.")
    dest.write_text("\n".join(output) + "\n", encoding="utf-8")


def _strip_ansi(text: str) -> str:
    return _ANSI.sub("", text)


def _parse_final_charges(text: str, natoms: int) -> Optional[List[float]]:
    lines = text.splitlines()
    result = None
    for index, line in enumerate(lines):
        if "Final atomic charges" not in line:
            continue
        values: dict[int, float] = {}
        for candidate in lines[index + 1:]:
            match = _FINAL_ATOM.match(candidate)
            if match:
                values[int(match.group(1))] = float(match.group(3))
                continue
            if values:
                break
        if len(values) == natoms:
            result = [values[i] for i in range(1, natoms + 1)]
    return result


def _parse_center_charges(text: str, natoms: int) -> Optional[List[float]]:
    lines = text.splitlines()
    result = None
    for index, line in enumerate(lines):
        if "Center" not in line or "Charge" not in line:
            continue
        values: dict[int, float] = {}
        for candidate in lines[index + 1:]:
            match = _CENTER_ATOM.match(candidate)
            if match:
                values[int(match.group(1))] = float(match.group(3))
                continue
            if values:
                break
        if len(values) == natoms:
            result = [values[i] for i in range(1, natoms + 1)]
    return result


def parse_multiwfn_charges(
    log_text: str, natoms: int, method: str
) -> Optional[List[float]]:
    text = _strip_ansi(log_text)
    if method == "resp":
        return _parse_center_charges(text, natoms) or _parse_final_charges(
            text, natoms
        )
    return _parse_final_charges(text, natoms) or _parse_center_charges(
        text, natoms
    )


def parse_bond_order_matrix(
    text: str, natoms: int
) -> Optional[List[List[float]]]:
    """Parse Multiwfn's ``bndmat.txt`` Mayer bond-order matrix.

    Multiwfn prints the matrix in blocks of up to five columns.  Each block
    starts with a header containing the column indices, followed by one row
    per atom.  The function returns a full ``natoms x natoms`` matrix or
    ``None`` if the matrix is incomplete.
    """
    lines = _strip_ansi(text).splitlines()
    start = None
    for index, line in enumerate(lines):
        if "Bond order matrix" in line:
            start = index + 1
    if start is None:
        return None

    matrix: List[List[Optional[float]]] = [
        [None for _ in range(natoms)] for _ in range(natoms)
    ]
    columns: List[int] = []
    for line in lines[start:]:
        tokens = line.split()
        if not tokens:
            continue
        # Column-index header: every token is a plain integer.
        if all(re.fullmatch(r"\d+", token) for token in tokens):
            columns = [int(token) for token in tokens]
            continue
        if not columns or not re.fullmatch(r"\d+", tokens[0]):
            continue
        row = int(tokens[0])
        values = tokens[1:]
        if len(values) != len(columns) or not (1 <= row <= natoms):
            continue
        for column, value_text in zip(columns, values):
            if not (1 <= column <= natoms):
                continue
            try:
                matrix[row - 1][column - 1] = float(value_text)
            except ValueError:
                continue

    if any(value is None for row in matrix for value in row):
        return None
    result = [[float(value) for value in row] for row in matrix]
    if any(not math.isfinite(value) for row in result for value in row):
        return None
    return result


class MultiwfnRunner:
    """Run Multiwfn in a dedicated work directory."""

    def __init__(self, path: str, workdir: Path):
        self.command = resolve_multiwfn(path)
        self.workdir = workdir
        try:
            self.workdir.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            raise SetupError(
                f"Cannot create Multiwfn work directory '{workdir}': {exc}"
            ) from exc
        self.env = os.environ.copy()
        self.env.setdefault("OMP_STACKSIZE", "200M")
        executable = Path(self.command[0])
        settings_dir = executable.parent
        if (settings_dir / "settings.ini").is_file():
            self.env["Multiwfnpath"] = str(settings_dir)

    def run(
        self, method: str, molden_name: str, natoms: int
    ) -> MultiwfnResult:
        if method not in _METHOD_MENU:
            raise InputError(f"Unsupported Multiwfn method '{method}'.")
        if not Path(self.workdir / molden_name).is_file():
            raise InputError(
                f"Molden file '{molden_name}' is missing in {self.workdir}."
            )

        menu = _METHOD_MENU[method]
        responses = menu + _POST_MENU[method]
        stdin = "\n".join(responses) + "\n"
        log_path = self.workdir / f"{Path(molden_name).stem}_{method}.log"
        bndmat_path = self.workdir / "bndmat.txt"
        if method == "mayer" and bndmat_path.exists():
            try:
                bndmat_path.unlink()
            except OSError:
                pass
        start = time.time()

        try:
            with log_path.open("w", encoding="utf-8", errors="replace") as handle:
                completed = subprocess.run(
                    [*self.command, molden_name],
                    input=stdin,
                    text=True,
                    cwd=str(self.workdir),
                    stdout=handle,
                    stderr=subprocess.STDOUT,
                    env=self.env,
                )
        except OSError as exc:
            return MultiwfnResult(
                success=False,
                charges=None,
                log_path=log_path,
                message=f"Could not start Multiwfn: {exc}",
                duration=time.time() - start,
            )

        log_text = log_path.read_text(encoding="utf-8", errors="replace")
        if method == "mayer":
            matrix = None
            if bndmat_path.is_file():
                try:
                    matrix = parse_bond_order_matrix(
                        bndmat_path.read_text(encoding="utf-8", errors="replace"),
                        natoms,
                    )
                except OSError:
                    matrix = None
                destination = (
                    self.workdir / f"{Path(molden_name).stem}_mayer_bndmat.txt"
                )
                try:
                    bndmat_path.replace(destination)
                except OSError:
                    pass
            success = matrix is not None
            if success:
                message = "OK"
            else:
                tail = " | ".join(
                    line
                    for line in _strip_ansi(log_text).splitlines()[-8:]
                    if line.strip()
                )
                message = f"Could not parse Mayer bond order matrix: {tail}"
            return MultiwfnResult(
                success=success,
                charges=None,
                log_path=log_path,
                message=message,
                duration=time.time() - start,
                bond_order_matrix=matrix,
            )

        charges = parse_multiwfn_charges(log_text, natoms, method)
        success = charges is not None
        if success:
            message = "OK"
        else:
            tail = " | ".join(
                line
                for line in _strip_ansi(log_text).splitlines()[-8:]
                if line.strip()
            )
            message = f"Could not parse {method.upper()} charges: {tail}"
        return MultiwfnResult(
            success=success,
            charges=charges,
            log_path=log_path,
            message=message,
            duration=time.time() - start,
        )

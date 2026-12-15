"""Parsers for ORCA output files.

Only the quantities IRCA needs are extracted:

* total charge / multiplicity (from the IRC output);
* the IRC path summary (step, energy, TS marker);
* the final single-point energy (from complex/fragment jobs);
* Mulliken and Hirshfeld atomic charges/spin populations.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional, Tuple

from .errors import InputError

_ATOM_CHARGE = re.compile(
    r"^\s*(\d+)\s+([A-Za-z]{1,2})\s*:\s*"
    r"(-?\d+\.\d+(?:[EeDd][+-]?\d+)?)"
    r"(?:\s+(-?\d+\.\d+(?:[EeDd][+-]?\d+)?))?\s*$"
)
_HIRSHFELD_ATOM = re.compile(
    r"^\s*(\d+)\s+([A-Za-z]{1,2})\s+"
    r"(-?\d+\.\d+(?:[EeDd][+-]?\d+)?)"
    r"(?:\s+(-?\d+\.\d+(?:[EeDd][+-]?\d+)?))?\s*$"
)
_SUMMARY_ROW = re.compile(
    r"^\s*(\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+"
    r"(-?\d+\.\d+)\s+(-?\d+\.\d+)(.*)$"
)
_FLOAT = r"(-?\d+\.\d+(?:[EeDd][+-]?\d+)?)"


def _to_float(text: str) -> float:
    return float(text.replace("D", "E").replace("d", "e"))


@dataclass
class IRCPoint:
    step: int
    energy: float
    is_ts: bool = False


@dataclass
class OrcaIRC:
    charge: int
    mult: int
    natoms: Optional[int]
    points: List[IRCPoint] = field(default_factory=list)
    final_energy: Optional[float] = None
    text: str = ""


def read_text(path: Path) -> str:
    try:
        return path.read_text(encoding="utf-8-sig", errors="replace")
    except OSError as exc:
        raise InputError(f"Cannot read ORCA output '{path}': {exc}") from exc


def parse_charge_mult(text: str) -> Tuple[int, int]:
    """Extract the total charge and multiplicity from an ORCA output."""
    charge = None
    mult = None

    match = re.search(
        r"Total Charge\s+Charge\s+\.{3,}\s*(-?\d+)", text, re.IGNORECASE
    )
    if match:
        charge = int(match.group(1))
    match = re.search(
        r"Multiplicity\s+Mult\s+\.{3,}\s*(\d+)", text, re.IGNORECASE
    )
    if match:
        mult = int(match.group(1))

    if charge is None or mult is None:
        # Fallback for files where the population block was not printed.
        match = re.search(r"^\s*\*xyz\s+(-?\d+)\s+(\d+)\s*$", text, re.MULTILINE)
        if match:
            charge = int(match.group(1))
            mult = int(match.group(2))

    if charge is None or mult is None:
        raise InputError(
            "Could not determine the total charge/multiplicity from the ORCA "
            "output. Expected a 'Total Charge ...' / 'Multiplicity ...' block."
        )
    return charge, mult


def parse_natoms(text: str) -> Optional[int]:
    match = re.search(r"Nr\.\s*of\s*atoms\s+\.{3,}\s*(\d+)", text, re.IGNORECASE)
    if match:
        return int(match.group(1))
    match = re.search(r"Number\s+of\s+atoms\s+\.{3,}\s*(\d+)", text, re.IGNORECASE)
    if match:
        return int(match.group(1))
    return None


def parse_final_energy(text: str) -> Optional[float]:
    matches = list(
        re.finditer(r"FINAL SINGLE POINT ENERGY\s+" + _FLOAT, text, re.IGNORECASE)
    )
    if not matches:
        return None
    return _to_float(matches[-1].group(1))


def parse_irc_summary(text: str) -> List[IRCPoint]:
    """Parse the last ``IRC PATH SUMMARY`` table in an ORCA output."""
    header = None
    for match in re.finditer(r"IRC\s+PATH\s+SUMMARY", text, re.IGNORECASE):
        header = match
    if header is None:
        return []

    lines = text[header.end():].splitlines()
    points: List[IRCPoint] = []
    started = False
    for line in lines:
        match = _SUMMARY_ROW.match(line)
        if match:
            started = True
            tail = match.group(6).upper()
            points.append(
                IRCPoint(
                    step=int(match.group(1)),
                    energy=_to_float(match.group(2)),
                    is_ts=("<=" in tail and "TS" in tail),
                )
            )
            continue
        if started:
            if not line.strip():
                break
            if "SUGGESTED" in line.upper():
                break
    return points


def parse_orca_irc(path: Path) -> OrcaIRC:
    text = read_text(path)
    charge, mult = parse_charge_mult(text)
    return OrcaIRC(
        charge=charge,
        mult=mult,
        natoms=parse_natoms(text),
        points=parse_irc_summary(text),
        final_energy=parse_final_energy(text),
        text=text,
    )


def _parse_atom_block(
    lines: List[str],
    start: int,
    natoms: int,
    pattern: re.Pattern,
) -> Optional[Tuple[List[float], List[float]]]:
    """Parse up to ``natoms`` atom lines following ``start``."""
    charges: List[float] = []
    spins: List[float] = []
    for line in lines[start:]:
        if len(charges) == natoms:
            break
        match = pattern.match(line)
        if match:
            charges.append(_to_float(match.group(3)))
            spins.append(_to_float(match.group(4)) if match.group(4) else 0.0)
            continue
        if charges:
            # The atom table is contiguous; a non-matching line ends it.
            break
        # Before the first atom, skip separators and descriptive lines.
    if len(charges) != natoms:
        return None
    return charges, spins


def parse_mulliken(
    text: str, natoms: int
) -> Optional[Tuple[List[float], List[float]]]:
    """Return (charges, spin populations) from the last Mulliken table."""
    lines = text.splitlines()
    result = None
    for index, line in enumerate(lines):
        if re.match(
            r"^\s*MULLIKEN\s+ATOMIC\s+CHARGES(?:\s+AND\s+SPIN\s+POPULATIONS)?\s*$",
            line,
            re.IGNORECASE,
        ):
            parsed = _parse_atom_block(lines, index + 1, natoms, _ATOM_CHARGE)
            if parsed is not None:
                result = parsed
    return result


def parse_hirshfeld(
    text: str, natoms: int
) -> Optional[Tuple[List[float], List[float]]]:
    """Return (charges, spin populations) from the last Hirshfeld table."""
    lines = text.splitlines()
    result = None
    for index, line in enumerate(lines):
        if re.match(r"^\s*HIRSHFELD\s+ANALYSIS\s*$", line, re.IGNORECASE):
            parsed = _parse_atom_block(lines, index + 1, natoms, _HIRSHFELD_ATOM)
            if parsed is not None:
                result = parsed
    return result


def normal_termination(text: str) -> bool:
    return "ORCA TERMINATED NORMALLY" in text.upper()


def has_scf_error(text: str) -> bool:
    lowered = text.lower()
    return "scf not converged" in lowered or "aborting the run" in lowered

"""XYZ trajectory handling and molecular geometry helpers."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Sequence, Tuple

from .errors import InputError
from .periodic_table import atomic_mass, canonical_symbol

BOHR_PER_ANGSTROM = 1.0 / 0.529177210903
_ENERGY_AT_END = re.compile(r"(-?\d+\.\d+(?:[EeDd][+-]?\d+)?)\s*$")


@dataclass
class Frame:
    """One XYZ frame (coordinates in Angstrom)."""

    index: int  # 1-based frame number
    comment: str
    symbols: List[str]
    coords: List[Tuple[float, float, float]]
    energy: Optional[float] = None

    @property
    def natoms(self) -> int:
        return len(self.symbols)


def _parse_energy(comment: str) -> Optional[float]:
    match = _ENERGY_AT_END.search(comment.strip())
    if not match:
        return None
    try:
        return float(match.group(1).replace("D", "E").replace("d", "e"))
    except ValueError:
        return None


def read_xyz_frames(path: Path) -> List[Frame]:
    """Read a (possibly multi-frame) XYZ file.

    ORCA writes its full IRC trajectory as a sequence of ordinary XYZ frames,
    with the electronic energy at the end of each comment line.
    """
    try:
        lines = path.read_text(encoding="utf-8-sig", errors="replace").splitlines()
    except OSError as exc:
        raise InputError(f"Cannot read trajectory file '{path}': {exc}") from exc

    frames: List[Frame] = []
    i = 0
    expected_symbols: Optional[List[str]] = None

    while i < len(lines):
        while i < len(lines) and not lines[i].strip():
            i += 1
        if i >= len(lines):
            break

        count_text = lines[i].strip()
        try:
            natoms = int(count_text)
        except ValueError as exc:
            raise InputError(
                f"Trajectory '{path}': expected an atom count at line {i + 1}, "
                f"got '{count_text}'."
            ) from exc
        if natoms <= 0:
            raise InputError(f"Trajectory '{path}': invalid atom count {natoms}.")
        i += 1
        if i >= len(lines):
            raise InputError(f"Trajectory '{path}': missing comment line after atom count.")
        comment = lines[i]
        i += 1

        symbols: List[str] = []
        coords: List[Tuple[float, float, float]] = []
        for atom_index in range(natoms):
            if i >= len(lines):
                raise InputError(
                    f"Trajectory '{path}': unexpected end of file in frame "
                    f"{len(frames) + 1}."
                )
            fields = lines[i].split()
            i += 1
            if len(fields) < 4:
                raise InputError(
                    f"Trajectory '{path}', frame {len(frames) + 1}: "
                    f"malformed coordinate line: '{lines[i - 1]}'."
                )
            symbol = canonical_symbol(fields[0])
            if symbol is None:
                raise InputError(
                    f"Trajectory '{path}': unknown element symbol '{fields[0]}' "
                    f"in frame {len(frames) + 1}."
                )
            try:
                xyz = (float(fields[1]), float(fields[2]), float(fields[3]))
            except ValueError as exc:
                raise InputError(
                    f"Trajectory '{path}', frame {len(frames) + 1}: "
                    f"invalid coordinates: '{lines[i - 1]}'."
                ) from exc
            symbols.append(symbol)
            coords.append(xyz)

        if expected_symbols is None:
            expected_symbols = symbols
        elif symbols != expected_symbols:
            raise InputError(
                f"Trajectory '{path}': frame {len(frames) + 1} has different "
                "elements/atom order than the first frame."
            )

        frames.append(
            Frame(
                index=len(frames) + 1,
                comment=comment,
                symbols=symbols,
                coords=coords,
                energy=_parse_energy(comment),
            )
        )

    if not frames:
        raise InputError(f"Trajectory '{path}' contains no XYZ frames.")
    return frames


def distance(a: Sequence[float], b: Sequence[float]) -> float:
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def angle(a: Sequence[float], b: Sequence[float], c: Sequence[float]) -> float:
    """Angle A-B-C in degrees."""
    u = [a[i] - b[i] for i in range(3)]
    v = [c[i] - b[i] for i in range(3)]
    nu = math.sqrt(sum(value * value for value in u))
    nv = math.sqrt(sum(value * value for value in v))
    if nu == 0.0 or nv == 0.0:
        return float("nan")
    cosine = sum(u[i] * v[i] for i in range(3)) / (nu * nv)
    cosine = max(-1.0, min(1.0, cosine))
    return math.degrees(math.acos(cosine))


def dihedral(
    a: Sequence[float],
    b: Sequence[float],
    c: Sequence[float],
    d: Sequence[float],
) -> float:
    """Signed dihedral angle A-B-C-D in degrees, in (-180, 180]."""
    b0 = [a[i] - b[i] for i in range(3)]
    b1 = [c[i] - b[i] for i in range(3)]
    b2 = [d[i] - c[i] for i in range(3)]
    norm = math.sqrt(sum(value * value for value in b1))
    if norm == 0.0:
        return float("nan")
    b1 = [value / norm for value in b1]

    def project(vector: Sequence[float]) -> List[float]:
        dot = sum(vector[i] * b1[i] for i in range(3))
        return [vector[i] - dot * b1[i] for i in range(3)]

    v = project(b0)
    w = project(b2)
    x = sum(v[i] * w[i] for i in range(3))
    cross = [
        b1[1] * v[2] - b1[2] * v[1],
        b1[2] * v[0] - b1[0] * v[2],
        b1[0] * v[1] - b1[1] * v[0],
    ]
    y = sum(cross[i] * w[i] for i in range(3))
    return math.degrees(math.atan2(y, x))


def mass_weighted_coordinate(
    frames: Sequence[Frame], ts_index: int
) -> List[float]:
    """Cumulative mass-weighted path length for an IRC trajectory.

    The coordinate is zero at the TS frame, negative on the backward side and
    positive on the forward side.  Units are bohr * sqrt(amu), i.e. the
    conventional atomic unit of an IRC reaction coordinate.
    """
    if not frames:
        return []
    if ts_index < 0 or ts_index >= len(frames):
        raise InputError(f"TS frame index {ts_index} is outside the trajectory.")

    steps: List[float] = []
    for left, right in zip(frames, frames[1:]):
        total = 0.0
        for symbol, xyz_left, xyz_right in zip(
            left.symbols, left.coords, right.coords
        ):
            mass = atomic_mass(symbol)
            delta = sum(
                ((xyz_right[i] - xyz_left[i]) * BOHR_PER_ANGSTROM) ** 2
                for i in range(3)
            )
            total += mass * delta
        steps.append(math.sqrt(total))

    coordinate = [0.0] * len(frames)
    for i in range(ts_index + 1, len(frames)):
        coordinate[i] = coordinate[i - 1] + steps[i - 1]
    for i in range(ts_index - 1, -1, -1):
        coordinate[i] = coordinate[i + 1] - steps[i]
    return coordinate


def fragment_geometry(
    frame: Frame, atom_indices_1based: Sequence[int]
) -> Tuple[List[str], List[Tuple[float, float, float]]]:
    """Extract a fragment's symbols and coordinates from a frame."""
    symbols: List[str] = []
    coords: List[Tuple[float, float, float]] = []
    for atom in atom_indices_1based:
        index = atom - 1
        if index < 0 or index >= frame.natoms:
            raise InputError(
                f"Atom {atom} is outside the trajectory (1..{frame.natoms})."
            )
        symbols.append(frame.symbols[index])
        coords.append(frame.coords[index])
    return symbols, coords


def geometry_value(request, frame: Frame) -> float:
    """Evaluate a B/A/D request on one frame (Angstrom/degrees)."""
    points = [frame.coords[atom - 1] for atom in request.atoms]
    if request.kind == "B":
        return distance(points[0], points[1])
    if request.kind == "A":
        return angle(points[0], points[1], points[2])
    if request.kind == "D":
        return dihedral(points[0], points[1], points[2], points[3])
    raise ValueError(f"Unsupported geometry request: {request.kind}")

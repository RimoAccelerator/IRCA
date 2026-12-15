"""Mapping of trajectory frames to ORCA IRC path-summary steps."""

from __future__ import annotations

from typing import List, Optional, Sequence, Tuple

from .errors import InputError
from .orca_output import IRCPoint
from .trajectory import Frame, mass_weighted_coordinate

ENERGY_TOLERANCE = 1.0e-4


def _nearest_point(
    energy: float, points: Sequence[IRCPoint], used: set
) -> Optional[int]:
    best_index = None
    best_difference = None
    for index, point in enumerate(points):
        if index in used:
            continue
        difference = abs(point.energy - energy)
        if best_difference is None or difference < best_difference:
            best_index = index
            best_difference = difference
    if best_index is None or best_difference is None:
        return None
    if best_difference > ENERGY_TOLERANCE:
        return None
    return best_index


def map_frames(
    frames: Sequence[Frame], points: Sequence[IRCPoint]
) -> Tuple[List[Optional[IRCPoint]], List[str]]:
    """Associate each XYZ frame with an IRC path-summary row.

    ORCA's full trajectory is normally written in exactly the same order as
    the path summary.  Energy matching is used as a check and as a fallback
    when the trajectory contains a subset of the frames.
    """
    warnings: List[str] = []
    if not points:
        warnings.append(
            "No IRC PATH SUMMARY was found in the ORCA output; the reaction "
            "coordinate will be computed from the trajectory only."
        )
        return [None] * len(frames), warnings

    mapping: List[Optional[IRCPoint]] = [None] * len(frames)
    used: set = set()
    matched = 0
    for frame in frames:
        if frame.energy is None:
            continue
        index = _nearest_point(frame.energy, points, used)
        if index is not None:
            mapping[frame.index - 1] = points[index]
            used.add(index)
            matched += 1

    if matched == len(frames):
        # Verify uniqueness (the loop above already guarantees unique matches).
        steps = [point.step for point in mapping if point is not None]
        if steps != sorted(steps):
            warnings.append(
                "Trajectory frames are not in increasing IRC-step order; the "
                "mass-weighted reaction coordinate may be unreliable."
            )
        if len(frames) == len(points):
            # Keep the natural order if the energy match is complete but the
            # frame order differs from the summary order.
            if [point.step for point in mapping if point] != [
                point.step for point in points
            ]:
                warnings.append(
                    "Trajectory frames were matched to IRC steps by energy, not "
                    "by file order."
                )
        return mapping, warnings

    # Energy matching failed for at least one frame.
    if len(frames) == len(points):
        warnings.append(
            "Frame energies could not all be matched to the IRC summary; "
            "falling back to file order."
        )
        return list(points), warnings

    missing = [
        frame.index for frame, point in zip(frames, mapping) if point is None
    ]
    raise InputError(
        "The trajectory contains "
        f"{len(frames)} frames but the IRC summary contains {len(points)} steps, "
        "and energy matching failed for frame(s) "
        f"{missing}. Refusing to guess the frame/structure correspondence."
    )


def ts_frame_index(
    frames: Sequence[Frame],
    mapping: Sequence[Optional[IRCPoint]],
) -> int:
    """Return the 0-based index of the TS frame."""
    for index, point in enumerate(mapping):
        if point is not None and point.is_ts:
            return index

    # No explicit "<= TS" marker.  The TS is normally the highest point.
    energies = []
    for index, frame in enumerate(frames):
        if mapping[index] is not None:
            energies.append((mapping[index].energy, index))
        elif frame.energy is not None:
            energies.append((frame.energy, index))
    if energies:
        return max(energies)[1]
    return 0


def step_numbers(
    frames: Sequence[Frame], mapping: Sequence[Optional[IRCPoint]]
) -> List[int]:
    """Step number shown in the property table (IRC step if available)."""
    return [
        point.step if point is not None else frame.index
        for frame, point in zip(frames, mapping)
    ]


def reaction_coordinates(
    frames: Sequence[Frame], ts_index: int
) -> List[float]:
    return mass_weighted_coordinate(frames, ts_index)

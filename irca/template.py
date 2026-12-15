"""ORCA input-template rendering.

The template is treated as opaque text: IRCA only substitutes the three
documented placeholders.  When a Hirshfeld/Mulliken analysis is requested,
IRCA additionally makes sure the corresponding ORCA ``%output`` print option
is enabled, without disturbing any other template content.
"""

from __future__ import annotations

import re
from typing import List, Sequence, Tuple

from .config import Settings
from .errors import InputError

def has_active_placeholder(template: str, placeholder: str) -> bool:
    """True if ``placeholder`` occurs outside ORCA comment lines."""
    for line in template.splitlines():
        if line.lstrip().startswith("#"):
            continue
        if placeholder in line:
            return True
    return False


def coordinate_block(
    symbols: Sequence[str], coords: Sequence[Sequence[float]]
) -> str:
    """Format coordinates as an ORCA ``*xyz`` body."""
    lines = []
    for symbol, xyz in zip(symbols, coords):
        lines.append(
            f"{symbol:<3s} {xyz[0]: .10f} {xyz[1]: .10f} {xyz[2]: .10f}"
        )
    return "\n".join(lines)


def render_template(
    template: str,
    charge: int,
    mult: int,
    symbols: Sequence[str],
    coords: Sequence[Sequence[float]],
) -> str:
    """Substitute ``{charge}``, ``{mult}`` and ``{coord}`` in the template."""
    if not has_active_placeholder(template, "{coord}"):
        raise InputError("The template does not contain an active {coord} placeholder.")
    text = template
    text = text.replace("{charge}", str(charge))
    text = text.replace("{mult}", str(mult))
    text = text.replace("{coord}", coordinate_block(symbols, coords))
    return text


def _is_comment(line: str) -> bool:
    return line.lstrip().startswith("#")


def _find_output_blocks(lines: List[str]) -> List[Tuple[int, int]]:
    """Return (start, end) line indices of active ``%output`` blocks."""
    blocks: List[Tuple[int, int]] = []
    i = 0
    while i < len(lines):
        if _is_comment(lines[i]):
            i += 1
            continue
        if lines[i].lstrip().lower().startswith("%output"):
            start = i
            end = None
            for j in range(i, len(lines)):
                if _is_comment(lines[j]):
                    continue
                if re.search(r"\bend\b", lines[j], re.IGNORECASE):
                    end = j
                    break
            if end is None:
                raise InputError(
                    "The template contains a %output block without a closing 'end'."
                )
            blocks.append((start, end))
            i = end + 1
            continue
        i += 1
    return blocks


def _set_option_in_block(
    lines: List[str], start: int, end: int, option: str, value: int
) -> bool:
    """Insert/replace ``option value`` in one %output block.

    Returns True if the option was inserted (as opposed to replaced).
    """
    pattern = re.compile(re.escape(option) + r"\]\s+(\d+)", re.IGNORECASE)
    for i in range(start, end + 1):
        if _is_comment(lines[i]):
            continue
        match = pattern.search(lines[i])
        if match:
            old_value = int(match.group(1))
            # Never reduce an already stronger print level.
            if old_value >= value:
                return False
            lines[i] = (
                lines[i][: match.start()]
                + option
                + "] "
                + str(value)
                + lines[i][match.end():]
            )
            return False

    inserted = f"Print[{option}] {value}"
    if start == end:
        # Single-line block such as "%output Print[P_Mulliken] 1 end".
        end_match = re.search(r"\bend\b", lines[start], re.IGNORECASE)
        assert end_match is not None
        before = lines[start][: end_match.start()].rstrip()
        after = lines[start][end_match.start():]
        lines[start] = f"{before} {inserted} {after}"
    else:
        lines.insert(end, inserted)
    return True


def ensure_print_option(template: str, option: str, value: int) -> str:
    """Ensure ``%output Print[P_xxx] value`` is present in the template."""
    lines = template.splitlines()
    blocks = _find_output_blocks(lines)
    if blocks:
        # Prefer an existing occurrence in whichever %output block contains it.
        pattern = re.compile(re.escape(option) + r"\]\s+(\d+)", re.IGNORECASE)
        for block_start, block_end in blocks:
            for i in range(block_start, block_end + 1):
                if _is_comment(lines[i]):
                    continue
                if pattern.search(lines[i]):
                    _set_option_in_block(
                        lines, block_start, block_end, option, value
                    )
                    return "\n".join(lines) + "\n"
        _set_option_in_block(lines, blocks[0][0], blocks[0][1], option, value)
        return "\n".join(lines) + "\n"

    # No %output block: add a self-contained one at the top.
    lines.insert(0, f"%output Print[{option}] {value} end")
    return "\n".join(lines) + "\n"


def needs_hirshfeld(settings: Settings) -> bool:
    return any(
        request.kind == "pop" and request.method == "hirshfeld"
        for request in settings.outputs
    )


def needs_mulliken(settings: Settings) -> bool:
    return any(
        (request.kind == "pop" and request.method == "mulliken")
        or request.kind == "spin"
        for request in settings.outputs
    )


def needs_spin(settings: Settings) -> bool:
    return any(request.kind == "spin" for request in settings.outputs)


def complex_template(settings: Settings) -> str:
    """Template for complex jobs, with requested ORCA analyses enabled."""
    template = settings.template
    if needs_hirshfeld(settings):
        template = ensure_print_option(template, "P_Hirshfeld", 1)
    if needs_mulliken(settings):
        template = ensure_print_option(
            template, "P_Mulliken", 2 if needs_spin(settings) else 1
        )
    return template


def fragment_template(settings: Settings) -> str:
    """Template for fragment jobs.

    Fragment jobs only need an energy, so IRCA deliberately uses the original
    template and does not add expensive population analyses that were only
    requested for the complex.
    """
    return settings.template

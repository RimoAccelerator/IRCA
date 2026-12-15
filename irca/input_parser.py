"""Parser for the IRCA input file.

The format is deliberately forgiving:

* keys are case-insensitive and may appear in any order;
* everything after ``#`` is a comment (except inside the template block);
* fragment atom lists accept ``1,4,5-10``;
* the ORCA input template is copied verbatim between ``template`` and
  ``end template`` so that arbitrary ORCA syntax is preserved.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, List, Set, Tuple

from .config import Fragment, OutputRequest, Settings
from .errors import InputError

_FRAG_KEY = re.compile(r"^frag(\d+)$", re.IGNORECASE)
_CHARGE_KEY = re.compile(r"^charge(\d+)$", re.IGNORECASE)
_MULT_KEY = re.compile(r"^mult(\d+)$", re.IGNORECASE)
_ENERGY_KEY = re.compile(r"^e(\d+)$", re.IGNORECASE)
_RANGE = re.compile(r"^(\d+)\s*-\s*(\d+)$")
_FRAG_TARGET = re.compile(r"^frag(\d+)$", re.IGNORECASE)

_VALID_METHODS = {"mulliken", "hirshfeld", "cm5", "adch", "resp"}
_METHOD_DISPLAY = {
    "mulliken": "Mulliken",
    "hirshfeld": "Hirshfeld",
    "cm5": "CM5",
    "adch": "ADCH",
    "resp": "RESP",
}


def _strip_comment(line: str) -> str:
    """Remove a leading ``#`` comment.  A ``#`` anywhere starts a comment."""
    position = line.find("#")
    if position >= 0:
        line = line[:position]
    return line.rstrip()


def _split_key_value(line: str) -> Tuple[str, str]:
    """Split ``key value...`` at the first run of whitespace."""
    stripped = line.strip()
    if not stripped:
        return "", ""
    parts = stripped.split(None, 1)
    if len(parts) == 1:
        return parts[0], ""
    return parts[0], parts[1].strip()


def _is_template_start(line: str) -> bool:
    return _strip_comment(line).strip().lower() == "template"


def _is_template_end(line: str) -> bool:
    cleaned = _strip_comment(line).strip().lower()
    return cleaned in {"end template", "endtemplate"}


def _extract_template(lines: List[str]) -> Tuple[str, Set[int]]:
    """Return the template text and the set of consumed line indices."""
    starts = [i for i, line in enumerate(lines) if _is_template_start(line)]
    if not starts:
        raise InputError("No 'template' block was found in the input file.")
    if len(starts) > 1:
        raise InputError("More than one 'template' block was found; only one is allowed.")

    start = starts[0]
    end = None
    for i in range(start + 1, len(lines)):
        if _is_template_end(lines[i]):
            end = i
            break
    if end is None:
        raise InputError("The 'template' block is not closed by 'end template'.")

    content = "\n".join(lines[start + 1:end]).strip("\n")
    if not content.strip():
        raise InputError("The 'template' block is empty.")
    return content + "\n", set(range(start, end + 1))


def parse_atom_list(value: str, context: str = "fragment") -> List[int]:
    """Parse ``1,4,5-10`` (also spaces and semicolons are accepted)."""
    # Allow "5 - 10" as well as "5-10"; atom numbers are always positive.
    normalized = re.sub(r"\s*-\s*", "-", value)
    tokens = [token for token in re.split(r"[,;\s]+", normalized.strip()) if token]
    if not tokens:
        raise InputError(f"No atoms were given for {context}.")

    atoms: List[int] = []
    for token in tokens:
        match = _RANGE.match(token)
        if match:
            first, last = int(match.group(1)), int(match.group(2))
            if first < 1 or last < 1:
                raise InputError(f"Atom numbers must be >= 1 in {context}: '{token}'.")
            if first > last:
                first, last = last, first
            atoms.extend(range(first, last + 1))
            continue
        if not token.isdigit():
            raise InputError(f"Invalid atom number/range '{token}' in {context}.")
        number = int(token)
        if number < 1:
            raise InputError(f"Atom numbers must be >= 1 in {context}: '{token}'.")
        atoms.append(number)

    if len(set(atoms)) != len(atoms):
        duplicates = sorted({atom for atom in atoms if atoms.count(atom) > 1})
        raise InputError(
            f"Atom number(s) {duplicates} occur more than once in {context}."
        )
    # The geometry is written in its original order, independent of the
    # order in which the user listed the atoms.
    return sorted(atoms)


def _parse_bool(value: str, key: str) -> bool:
    text = value.strip().lower()
    if text in {"true", "yes", "on", "1"}:
        return True
    if text in {"false", "no", "off", "0", ""}:
        return False
    raise InputError(f"{key} must be true or false, got '{value}'.")


def _target_header(method: str, target: str, index: int) -> str:
    prefix = _METHOD_DISPLAY[method]
    if target == "frag":
        return f"{prefix}_Frag{index}"
    return f"{prefix}_{index}"


def _parse_output(value: str, line_number: int) -> OutputRequest:
    tokens = value.split()
    if not tokens:
        raise InputError(f"Empty 'output' line at line {line_number}.")
    kind = tokens[0].upper()

    if kind in {"B", "A", "D"}:
        arity = {"B": 2, "A": 3, "D": 4}[kind]
        if len(tokens) != arity + 1:
            raise InputError(
                f"Line {line_number}: 'output {kind}' needs {arity} atom numbers, "
                f"got {len(tokens) - 1}."
            )
        try:
            atoms = tuple(int(token) for token in tokens[1:])
        except ValueError as exc:
            raise InputError(
                f"Line {line_number}: atom numbers for 'output {kind}' must be integers."
            ) from exc
        if any(atom < 1 for atom in atoms):
            raise InputError(f"Line {line_number}: atom numbers must be >= 1.")
        header = f"{kind}_" + "_".join(str(atom) for atom in atoms)
        return OutputRequest(kind=kind, atoms=atoms, header=header)

    if kind == "BO":
        if len(tokens) != 3:
            raise InputError(
                f"Line {line_number}: 'output bo' needs exactly two atom numbers."
            )
        try:
            atoms = (int(tokens[1]), int(tokens[2]))
        except ValueError as exc:
            raise InputError(
                f"Line {line_number}: atom numbers for 'output bo' must be integers."
            ) from exc
        if any(atom < 1 for atom in atoms):
            raise InputError(f"Line {line_number}: atom numbers must be >= 1.")
        if atoms[0] == atoms[1]:
            raise InputError(
                f"Line {line_number}: 'output bo' requires two different atoms."
            )
        return OutputRequest(
            kind="bo",
            atoms=atoms,
            method="mayer",
            header=f"BO_{atoms[0]}_{atoms[1]}",
        )

    if kind == "POP":
        if len(tokens) != 4 or tokens[2].lower() != "on":
            raise InputError(
                f"Line {line_number}: expected 'output pop X on N' or "
                f"'output pop X on fragN'."
            )
        method = tokens[1].lower()
        if method not in _VALID_METHODS:
            raise InputError(
                f"Line {line_number}: unknown population method '{tokens[1]}'. "
                f"Valid methods: {', '.join(sorted(_VALID_METHODS))}."
            )
        target_text = tokens[3]
        frag_match = _FRAG_TARGET.match(target_text)
        if frag_match:
            target, index = "frag", int(frag_match.group(1))
            if index < 1:
                raise InputError(f"Line {line_number}: fragment numbers must be >= 1.")
        else:
            if not target_text.isdigit() or int(target_text) < 1:
                raise InputError(
                    f"Line {line_number}: target '{target_text}' must be an atom "
                    f"number or 'fragN'."
                )
            target, index = "atom", int(target_text)
        return OutputRequest(
            kind="pop",
            method=method,
            target=target,
            target_index=index,
            header=_target_header(method, target, index),
        )

    if kind == "SPIN":
        if len(tokens) != 3 or tokens[1].lower() != "on":
            raise InputError(
                f"Line {line_number}: expected 'output spin on N' or "
                f"'output spin on fragN'."
            )
        target_text = tokens[2]
        frag_match = _FRAG_TARGET.match(target_text)
        if frag_match:
            target, index = "frag", int(frag_match.group(1))
        else:
            if not target_text.isdigit() or int(target_text) < 1:
                raise InputError(
                    f"Line {line_number}: target '{target_text}' must be an atom "
                    f"number or 'fragN'."
                )
            target, index = "atom", int(target_text)
        if target == "frag":
            header = f"Spin_Frag{index}"
        else:
            header = f"Spin_{index}"
        return OutputRequest(
            kind="spin", target=target, target_index=index, header=header
        )

    raise InputError(f"Line {line_number}: unknown output type '{tokens[0]}'.")


def parse_input(path: Path) -> Settings:
    """Parse an IRCA input file and return a :class:`Settings` object."""
    try:
        raw_text = path.read_text(encoding="utf-8-sig")
    except UnicodeDecodeError:
        # Chinese Windows users often save text files as GBK/GB18030.
        try:
            raw_text = path.read_text(encoding="gb18030")
        except (OSError, UnicodeDecodeError) as exc:
            raise InputError(
                f"Input file '{path}' is neither valid UTF-8 nor GB18030 text."
            ) from exc
    except OSError as exc:
        raise InputError(f"Cannot read input file '{path}': {exc}") from exc

    lines = raw_text.splitlines()
    template, consumed = _extract_template(lines)

    settings = Settings(input_path=path, raw_text=raw_text, template=template)
    fragments: Dict[int, Fragment] = {}

    def get_fragment(index: int) -> Fragment:
        if index not in fragments:
            fragments[index] = Fragment(index=index)
        return fragments[index]

    for line_number, original in enumerate(lines, start=1):
        if (line_number - 1) in consumed:
            continue
        line = _strip_comment(original)
        if not line.strip():
            continue
        key, value = _split_key_value(line)
        key_lower = key.lower()

        if key_lower == "task_name":
            settings.task_name = value
        elif key_lower == "dias":
            settings.dias = _parse_bool(value, "dias")
        elif key_lower == "orca_path":
            settings.orca_path = value
        elif key_lower == "multiwfn_path":
            settings.multiwfn_path = value
        elif key_lower in {"irc_output", "irc_out", "irc"}:
            settings.irc_output = value
        elif key_lower in {"traj_xyz", "trajectory", "traj"}:
            settings.trajectory = value
        elif key_lower == "orca_2mkl_path":
            settings.orca_2mkl_path = value
        elif key_lower == "output":
            settings.outputs.append(_parse_output(value, line_number))
        elif _FRAG_KEY.match(key_lower):
            index = int(_FRAG_KEY.match(key_lower).group(1))
            fragment = get_fragment(index)
            if not value:
                raise InputError(f"Line {line_number}: fragment {index} has no atoms.")
            fragment.declared = True
            if value.strip().lower() == "rest":
                fragment.atoms = None
                fragment.rest = True
            else:
                fragment.atoms = parse_atom_list(value, f"fragment {index}")
                fragment.rest = False
        elif _CHARGE_KEY.match(key_lower):
            index = int(_CHARGE_KEY.match(key_lower).group(1))
            try:
                get_fragment(index).charge = int(value)
            except ValueError as exc:
                raise InputError(
                    f"Line {line_number}: charge{index} must be an integer."
                ) from exc
        elif _MULT_KEY.match(key_lower):
            index = int(_MULT_KEY.match(key_lower).group(1))
            try:
                get_fragment(index).mult = int(value)
            except ValueError as exc:
                raise InputError(
                    f"Line {line_number}: mult{index} must be an integer."
                ) from exc
            if get_fragment(index).mult < 1:
                raise InputError(f"Line {line_number}: mult{index} must be >= 1.")
        elif _ENERGY_KEY.match(key_lower):
            index = int(_ENERGY_KEY.match(key_lower).group(1))
            fragment = get_fragment(index)
            if value.strip():
                try:
                    fragment.energy = float(
                        value.strip().replace("D", "E").replace("d", "e")
                    )
                except ValueError as exc:
                    raise InputError(
                        f"Line {line_number}: e{index} must be a number."
                    ) from exc
        elif key_lower in {"end", "endtemplate"}:
            raise InputError(
                f"Line {line_number}: 'end template' without a matching 'template'."
            )
        else:
            settings.warnings.append(
                f"Line {line_number}: unknown keyword '{key}' was ignored."
            )

    settings.fragments = [fragments[index] for index in sorted(fragments)]
    if settings.fragments:
        expected = list(range(1, len(settings.fragments) + 1))
        actual = [fragment.index for fragment in settings.fragments]
        if actual != expected:
            raise InputError(
                "Fragments must be numbered contiguously starting at 1; "
                f"found fragments {actual}."
            )

    if settings.dias:
        if len(settings.fragments) < 2:
            raise InputError("dias is true, so at least two fragments must be defined.")
        for fragment in settings.fragments:
            if fragment.energy is None:
                raise InputError(
                    f"dias is true, but the reference energy e{fragment.index} is missing."
                )

    for fragment in settings.fragments:
        if fragment.is_rest and fragment.index == 1:
            raise InputError("frag1 cannot be 'rest'; define frag1 explicitly.")

    return settings

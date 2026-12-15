"""Trajectory-independent validation and fragment resolution."""

from __future__ import annotations

from typing import List

from .config import Settings
from .errors import InputError
from .template import has_active_placeholder


def resolve_fragments(settings: Settings, natoms: int) -> None:
    """Validate fragment definitions and fill ``Fragment.resolved_atoms``.

    ``rest`` is resolved only after every explicitly listed fragment is known,
    which makes conflicts (overlaps, duplicate ``rest``) easy to detect.
    """
    settings.natoms = natoms
    assigned: dict[int, int] = {}
    rest_fragments = []

    for fragment in settings.fragments:
        if not fragment.declared:
            raise InputError(
                f"Fragment {fragment.index} has charge/multiplicity/energy "
                "settings but no 'fragN' atom definition."
            )
        if fragment.is_rest:
            rest_fragments.append(fragment)
            continue
        if fragment.atoms is None:
            raise InputError(
                f"Fragment {fragment.index} has no atoms and is not 'rest'."
            )
        if not fragment.atoms:
            raise InputError(f"Fragment {fragment.index} contains no atoms.")
        for atom in fragment.atoms:
            if atom < 1 or atom > natoms:
                raise InputError(
                    f"Fragment {fragment.index} refers to atom {atom}, but the "
                    f"trajectory contains only atoms 1..{natoms}."
                )
            if atom in assigned:
                raise InputError(
                    f"Atom {atom} is defined in both fragment {assigned[atom]} "
                    f"and fragment {fragment.index}."
                )
            assigned[atom] = fragment.index
        fragment.resolved_atoms = sorted(fragment.atoms)

    if len(rest_fragments) > 1:
        indices = ", ".join(str(fragment.index) for fragment in rest_fragments)
        raise InputError(
            f"More than one fragment uses 'rest' (fragments {indices}); "
            "only one 'rest' fragment is allowed."
        )

    if rest_fragments:
        rest = rest_fragments[0]
        remaining = [atom for atom in range(1, natoms + 1) if atom not in assigned]
        if not remaining:
            raise InputError(
                f"Fragment {rest.index} is defined as 'rest', but no atoms remain "
                "unassigned. Check the atom lists of the other fragments."
            )
        rest.resolved_atoms = remaining

    if settings.dias:
        covered = set()
        for fragment in settings.fragments:
            covered.update(fragment.resolved_atoms)
        if len(covered) != natoms:
            missing = sorted(set(range(1, natoms + 1)) - covered)
            raise InputError(
                "dias is true, but the fragments do not cover all atoms; "
                f"missing atoms: {missing}."
            )
        charge_sum = sum(fragment.charge for fragment in settings.fragments)
        if charge_sum != settings.charge:
            raise InputError(
                "The sum of the fragment charges "
                f"({charge_sum}) does not equal the complex charge "
                f"({settings.charge})."
            )
        for fragment in settings.fragments:
            if fragment.energy is None:
                raise InputError(
                    f"dias is true, but e{fragment.index} is missing."
                )


def validate_outputs(settings: Settings, natoms: int) -> None:
    """Check atom/fragment references in the ``output`` requests."""
    for request in settings.outputs:
        if request.kind in {"B", "A", "D", "bo"}:
            for atom in request.atoms:
                if atom < 1 or atom > natoms:
                    raise InputError(
                        f"Output request '{request.header}' refers to atom {atom}, "
                        f"but the trajectory contains only atoms 1..{natoms}."
                    )
        elif request.kind in {"pop", "spin"}:
            if request.target == "atom":
                if request.target_index < 1 or request.target_index > natoms:
                    raise InputError(
                        f"Output request '{request.header}' refers to atom "
                        f"{request.target_index}, but the trajectory contains only "
                        f"atoms 1..{natoms}."
                    )
            else:
                if request.target_index not in settings.fragment_map:
                    raise InputError(
                        f"Output request '{request.header}' refers to fragment "
                        f"{request.target_index}, which is not defined."
                    )

    if any(request.needs_multiwfn for request in settings.outputs):
        if not settings.multiwfn_path:
            raise InputError(
                "A CM5/ADCH/RESP population analysis or Mayer bond order was "
                "requested, but Multiwfn_path is not set."
            )

    if not settings.orca_path:
        raise InputError("orca_path is not set.")

    if not has_active_placeholder(settings.template, "{coord}"):
        raise InputError("The template does not contain an active {coord} placeholder.")
    missing = [
        placeholder
        for placeholder in ("{charge}", "{mult}")
        if not has_active_placeholder(settings.template, placeholder)
    ]
    if missing:
        settings.warnings.append(
            "The template does not contain "
            + ", ".join(missing)
            + "; the corresponding value will not be substituted."
        )


def fragment_atoms_for_request(settings: Settings, index: int) -> List[int]:
    """Return 1-based atom indices of a fragment (already resolved)."""
    fragment = settings.fragment_map.get(index)
    if fragment is None:
        raise InputError(f"Fragment {index} is not defined.")
    if not fragment.resolved_atoms:
        raise InputError(f"Fragment {index} has no atoms.")
    return fragment.resolved_atoms

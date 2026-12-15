"""Data structures shared by the IRCA modules."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional, Tuple


@dataclass
class Fragment:
    """One user-defined fragment."""

    index: int
    # ``None`` means this fragment was declared with the keyword ``rest``.
    atoms: Optional[List[int]] = None
    charge: int = 0
    mult: int = 1
    energy: Optional[float] = None
    # True when a fragN line was seen (even if only chargeN/eN were given).
    declared: bool = False
    rest: bool = False
    # Filled in by ``resolve_fragments``.
    resolved_atoms: List[int] = field(default_factory=list)

    @property
    def is_rest(self) -> bool:
        return self.rest

    @property
    def name(self) -> str:
        return f"Frag{self.index}"


@dataclass(frozen=True)
class OutputRequest:
    """One line from the ``output`` section of the IRCA input."""

    kind: str  # "B", "A", "D", "pop", "spin"
    atoms: Tuple[int, ...] = ()
    method: str = ""  # mulliken/hirshfeld/cm5/adch/resp (only for "pop")
    target: str = "atom"  # "atom" or "frag"
    target_index: int = 0  # atom number or fragment number
    header: str = ""

    @property
    def needs_multiwfn(self) -> bool:
        if self.kind == "bo":
            return True
        return self.kind == "pop" and self.method in {"cm5", "adch", "resp"}


@dataclass
class Settings:
    """Fully parsed IRCA input (before trajectory-dependent validation)."""

    input_path: Path
    raw_text: str
    task_name: str = ""
    dias: bool = False
    fragments: List[Fragment] = field(default_factory=list)
    outputs: List[OutputRequest] = field(default_factory=list)
    orca_path: str = ""
    multiwfn_path: str = ""
    template: str = ""
    # Optional extensions: explicit structure file names inside the input file.
    irc_output: str = ""
    trajectory: str = ""
    # Optional override for the orca_2mkl executable (normally found next to orca).
    orca_2mkl_path: str = ""

    # Resolved absolute paths, filled in by the CLI.
    irc_path: Optional[Path] = None
    traj_path: Optional[Path] = None

    # Non-fatal parser messages (unknown keys, duplicate definitions, ...).
    warnings: List[str] = field(default_factory=list)

    # If true, keep ORCA scratch files (.gbw, .tmp, ...) after successful jobs.
    keep_intermediates: bool = False

    # Set after the IRC output / trajectory have been read.
    charge: int = 0
    mult: int = 1
    natoms: int = 0

    @property
    def fragment_map(self) -> dict:
        return {frag.index: frag for frag in self.fragments}

    def fragment(self, index: int) -> Fragment:
        return self.fragment_map[index]

"""Main IRCA workflow: complex jobs, properties and DIAS."""

from __future__ import annotations

import math
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from . import __version__
from .config import Fragment, OutputRequest, Settings
from .errors import HARTREE_TO_KCAL, InputError, SetupError
from .execution import (
    JobResult,
    cleanup_orca_aux,
    resolve_orca,
    resolve_orca_2mkl,
    run_orca,
    run_orca_2mkl,
)
from .mapping import reaction_coordinates, step_numbers
from .multiwfn import MultiwfnRunner, convert_orca_molden
from .orca_output import (
    OrcaIRC,
    parse_final_energy,
    parse_hirshfeld,
    parse_mulliken,
    read_text,
)
from .report import Column, ReportWriter, make_column
from .template import complex_template, fragment_template, render_template
from .trajectory import Frame, fragment_geometry, geometry_value


def sanitize_name(name: str) -> str:
    """Turn a task name into a safe file-name component."""
    allowed = set("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-_.")
    cleaned = "".join(char if char in allowed else "_" for char in name.strip())
    cleaned = "_".join(part for part in cleaned.split("_") if part)
    return cleaned or "irca"


def format_atom_ranges(atoms: Sequence[int]) -> str:
    """Compact representation such as ``1-22,24,26-29``."""
    if not atoms:
        return ""
    ordered = sorted(atoms)
    ranges = []
    start = previous = ordered[0]
    for atom in ordered[1:]:
        if atom == previous + 1:
            previous = atom
            continue
        ranges.append(str(start) if start == previous else f"{start}-{previous}")
        start = previous = atom
    ranges.append(str(start) if start == previous else f"{start}-{previous}")
    return ",".join(ranges)


@dataclass
class ComplexData:
    frame: Frame
    step: int
    irc: float
    job: Optional[JobResult] = None
    energy: Optional[float] = None
    mulliken_charges: Optional[List[float]] = None
    mulliken_spins: Optional[List[float]] = None
    hirshfeld_charges: Optional[List[float]] = None
    hirshfeld_spins: Optional[List[float]] = None
    multiwfn: Dict[str, Optional[List[float]]] = field(default_factory=dict)
    mayer_matrix: Optional[List[List[float]]] = None

    def charges_for(self, method: str) -> Optional[List[float]]:
        if method == "mulliken":
            return self.mulliken_charges
        if method == "hirshfeld":
            return self.hirshfeld_charges
        return self.multiwfn.get(method)


def _finite(value: Optional[float]) -> Optional[float]:
    if value is None:
        return None
    if isinstance(value, float) and (math.isnan(value) or math.isinf(value)):
        return None
    return value


class IRCAPipeline:
    """Execute all complex/fragment jobs and write the report."""

    def __init__(
        self,
        settings: Settings,
        irc: OrcaIRC,
        frames: Sequence[Frame],
        mapping: Sequence,
        ts_index: int,
        job_dir: Path,
        report: ReportWriter,
        multiwfn: Optional[MultiwfnRunner],
        log: Callable[[str], None] = print,
    ):
        self.settings = settings
        self.irc = irc
        self.frames = list(frames)
        self.mapping = list(mapping)
        self.ts_index = ts_index
        self.job_dir = job_dir
        self.report = report
        self.multiwfn = multiwfn
        self.log = log

        self.task = sanitize_name(settings.task_name or "irca")
        self.steps = step_numbers(self.frames, self.mapping)
        self.irc_coordinates = reaction_coordinates(self.frames, self.ts_index)

        self.orca_command = resolve_orca(settings.orca_path)
        self.orca_2mkl_command = None
        if any(request.needs_multiwfn for request in settings.outputs):
            self.orca_2mkl_command = resolve_orca_2mkl(
                settings.orca_path, settings.orca_2mkl_path
            )
            if self.orca_2mkl_command is None:
                raise SetupError(
                    "Multiwfn analyses were requested, but orca_2mkl could not be "
                    "found next to ORCA. Set orca_2mkl_path explicitly."
                )

        self.complex_tpl = complex_template(settings)
        self.fragment_tpl = fragment_template(settings)
        self.multiwfn_methods = sorted(
            {
                request.method
                for request in settings.outputs
                if request.needs_multiwfn
            }
        )

        self.property_columns = self._property_columns()
        self.dias_columns = self._dias_columns()

    # ------------------------------------------------------------------ report
    def _property_columns(self) -> List[Column]:
        columns = [
            make_column("Step", "{}", 6),
            make_column("IRC", "{:.6f}", 14),
        ]
        for request in self.settings.outputs:
            if request.kind in {"B", "A", "D", "bo"}:
                columns.append(make_column(request.header, "{:.6f}", 16))
            elif request.kind == "pop":
                columns.append(make_column(request.header, "{:.6f}", 18))
            else:
                columns.append(make_column(request.header, "{:.6f}", 16))
        return columns

    def _dias_columns(self) -> List[Column]:
        columns = [
            make_column("Step", "{}", 6),
            make_column("IRC", "{:.6f}", 14),
            make_column("E(complex)", "{:.8f}", 20),
        ]
        for fragment in self.settings.fragments:
            columns.append(make_column(f"E_frag{fragment.index}", "{:.8f}", 20))
        for fragment in self.settings.fragments:
            columns.append(
                make_column(f"Distorsion_frag{fragment.index}", "{:.4f}", 18)
            )
        columns.append(make_column("E_Interaction", "{:.4f}", 20))
        return columns

    def write_preamble(self) -> None:
        self.report.rule()
        self.report.write(f"IRCA {__version__}")
        self.report.write("IRC distortion/interaction and population analysis")
        self.report.rule()
        self.report.write(f"Started            : {time.ctime()}")
        self.report.write(f"Input file         : {self.settings.input_path}")
        self.report.write(f"ORCA IRC output    : {self.settings.irc_path}")
        self.report.write(f"Trajectory         : {self.settings.traj_path}")
        self.report.write(f"Task name          : {self.task}")
        self.report.write(
            f"Complex charge/mult: {self.settings.charge} {self.settings.mult}"
        )
        self.report.write(f"Frames             : {len(self.frames)}")
        self.report.write(f"ORCA               : {' '.join(self.orca_command)}")
        if self.multiwfn is not None:
            self.report.write(
                f"Multiwfn           : {' '.join(self.multiwfn.command)}"
            )
        else:
            self.report.write("Multiwfn           : not used")

        self.report.section("Input file")
        self.report.write(self.settings.raw_text.rstrip())

        if self.settings.fragments:
            self.report.write()
            self.report.write("Fragments:")
            for fragment in self.settings.fragments:
                atoms = format_atom_ranges(fragment.resolved_atoms)
                energy = (
                    f"{fragment.energy:.9f}"
                    if fragment.energy is not None
                    else "not given"
                )
                self.report.write(
                    f"  {fragment.name}: atoms {atoms} "
                    f"({len(fragment.resolved_atoms)} atoms), "
                    f"charge {fragment.charge}, mult {fragment.mult}, "
                    f"reference energy {energy} Eh"
                )

        if self.settings.warnings:
            self.report.section("Warnings")
            for warning in self.settings.warnings:
                self.report.write(f"- {warning}")

        self.report.section("Property")
        self.report.table_header(self.property_columns)

    # ------------------------------------------------------------------ helpers
    def _render(
        self,
        template: str,
        charge: int,
        mult: int,
        symbols: Sequence[str],
        coords: Sequence,
    ) -> str:
        return render_template(template, charge, mult, symbols, coords)

    def _complex_input_name(self, frame: Frame) -> str:
        return f"{self.task}_complex_{frame.index}.inp"

    def _fragment_input_name(self, fragment: Fragment, frame: Frame) -> str:
        return f"{self.task}_{fragment.name}_{frame.index}.inp"

    def _run_single_point(
        self,
        input_name: str,
        symbols: Sequence[str],
        coords: Sequence,
        charge: int,
        mult: int,
        template: str,
    ) -> Tuple[JobResult, Path]:
        input_path = self.job_dir / input_name
        output_path = input_path.with_suffix(".out")
        try:
            input_path.write_text(
                self._render(template, charge, mult, symbols, coords),
                encoding="utf-8",
            )
        except OSError as exc:
            return (
                JobResult(
                    success=False,
                    returncode=None,
                    output_path=output_path,
                    message=f"Could not write ORCA input: {exc}",
                ),
                output_path,
            )
        result = run_orca(self.orca_command, input_path, output_path)
        return result, output_path

    # -------------------------------------------------------------- properties
    def _prepare_multiwfn_charges(
        self, frame: Frame, input_name: str
    ) -> Tuple[
        Dict[str, Optional[List[float]]], Optional[List[List[float]]]
    ]:
        charges: Dict[str, Optional[List[float]]] = {
            method: None
            for method in self.multiwfn_methods
            if method != "mayer"
        }
        matrix: Optional[List[List[float]]] = None
        if not self.multiwfn_methods:
            return charges, matrix
        assert self.multiwfn is not None
        assert self.orca_2mkl_command is not None

        base = Path(input_name).stem
        raw_candidates = [
            self.job_dir / f"{base}.molden.input",
            self.job_dir / f"{base}.molden",
        ]
        raw_molden = next(
            (path for path in raw_candidates if path.is_file()), raw_candidates[0]
        )
        converted = self.multiwfn.workdir / f"{base}.molden"

        result = run_orca_2mkl(
            self.orca_2mkl_command,
            base,
            self.job_dir,
            self.multiwfn.workdir / f"{base}_orca2mkl.log",
        )
        if not raw_molden.is_file():
            raw_molden = next(
                (path for path in raw_candidates if path.is_file()), raw_molden
            )
        if not raw_molden.is_file():
            self.log(
                f"    WARNING: orca_2mkl did not produce {base}.molden.input: "
                f"{result.message}"
            )
            return charges, matrix
        try:
            convert_orca_molden(raw_molden, converted)
            if (
                raw_molden.name.endswith(".molden.input")
                and not self.settings.keep_intermediates
            ):
                raw_molden.unlink()
        except (InputError, OSError) as exc:
            self.log(f"    WARNING: {exc}")
            return charges, matrix

        for method in self.multiwfn_methods:
            outcome = self.multiwfn.run(method, converted.name, frame.natoms)
            if method == "mayer":
                matrix = outcome.bond_order_matrix
            else:
                charges[method] = outcome.charges
            if not outcome.success:
                self.log(f"    WARNING: {outcome.message}")
        return charges, matrix

    def _complex_data(self, frame: Frame, step: int, irc_value: float) -> ComplexData:
        data = ComplexData(frame=frame, step=step, irc=irc_value)
        input_name = self._complex_input_name(frame)
        result, output_path = self._run_single_point(
            input_name,
            frame.symbols,
            frame.coords,
            self.settings.charge,
            self.settings.mult,
            self.complex_tpl,
        )
        data.job = result
        if not result.success:
            self.log(f"    ERROR: {result.message}")
            return data

        text = read_text(output_path)
        data.energy = parse_final_energy(text)
        mulliken = parse_mulliken(text, frame.natoms)
        if mulliken is not None:
            data.mulliken_charges, data.mulliken_spins = mulliken
        hirshfeld = parse_hirshfeld(text, frame.natoms)
        if hirshfeld is not None:
            data.hirshfeld_charges, data.hirshfeld_spins = hirshfeld

        data.multiwfn, data.mayer_matrix = self._prepare_multiwfn_charges(
            frame, input_name
        )
        multiwfn_ok = all(
            (
                data.mayer_matrix is not None
                if method == "mayer"
                else data.multiwfn.get(method) is not None
            )
            for method in self.multiwfn_methods
        )
        if not self.settings.keep_intermediates and multiwfn_ok:
            cleanup_orca_aux(self.job_dir, Path(input_name).stem)
        return data

    def _evaluate(self, request: OutputRequest, data: ComplexData) -> Optional[float]:
        if request.kind in {"B", "A", "D"}:
            return _finite(geometry_value(request, data.frame))

        if request.kind == "bo":
            if data.mayer_matrix is None:
                return None
            first, second = request.atoms
            return _finite(data.mayer_matrix[first - 1][second - 1])

        if request.kind == "pop":
            charges = data.charges_for(request.method)
            if charges is None:
                return None
            if request.target == "atom":
                return _finite(charges[request.target_index - 1])
            fragment = self.settings.fragment(request.target_index)
            return _finite(
                sum(charges[atom - 1] for atom in fragment.resolved_atoms)
            )

        if request.kind == "spin":
            spins = data.mulliken_spins
            if spins is None:
                return None
            if request.target == "atom":
                return _finite(spins[request.target_index - 1])
            fragment = self.settings.fragment(request.target_index)
            return _finite(sum(spins[atom - 1] for atom in fragment.resolved_atoms))

        return None

    # -------------------------------------------------------------------- DIAS
    def _fragment_energy(
        self, fragment: Fragment, frame: Frame
    ) -> Optional[float]:
        symbols, coords = fragment_geometry(frame, fragment.resolved_atoms)
        input_name = self._fragment_input_name(fragment, frame)
        result, output_path = self._run_single_point(
            input_name,
            symbols,
            coords,
            fragment.charge,
            fragment.mult,
            self.fragment_tpl,
        )
        if not result.success:
            self.log(f"    ERROR ({fragment.name}): {result.message}")
            return None
        text = read_text(output_path)
        energy = parse_final_energy(text)
        if energy is not None and not self.settings.keep_intermediates:
            cleanup_orca_aux(self.job_dir, Path(input_name).stem)
        return energy

    def _dias_values(
        self,
        data: ComplexData,
        fragment_energies: Sequence[Optional[float]],
    ) -> List[Optional[float]]:
        values: List[Optional[float]] = [data.step, data.irc, data.energy]
        values.extend(fragment_energies)

        for fragment, energy in zip(self.settings.fragments, fragment_energies):
            if energy is None or fragment.energy is None:
                values.append(None)
            else:
                values.append((energy - fragment.energy) * HARTREE_TO_KCAL)

        if data.energy is None or any(energy is None for energy in fragment_energies):
            values.append(None)
        else:
            interaction = data.energy - sum(
                energy for energy in fragment_energies if energy is not None
            )
            values.append(interaction * HARTREE_TO_KCAL)
        return values

    # --------------------------------------------------------------------- run
    def run(self) -> None:
        self.write_preamble()
        complex_data: List[ComplexData] = []

        total = len(self.frames)
        for index, frame in enumerate(self.frames):
            step = self.steps[index]
            irc_value = self.irc_coordinates[index]
            self.log(
                f"[complex {index + 1}/{total}] "
                f"{self._complex_input_name(frame)} (step {step})"
            )
            data = self._complex_data(frame, step, irc_value)
            complex_data.append(data)
            row = [data.step, data.irc]
            row.extend(self._evaluate(request, data) for request in self.settings.outputs)
            self.report.table_row(self.property_columns, row)
            if data.job is not None:
                self.log(f"    {data.job.message} ({data.job.duration:.1f} s)")

        self.report.write()
        self.report.write(
            "IRC is the mass-weighted cumulative path coordinate with TS = 0, "
            "in bohr*sqrt(amu)."
        )
        self.report.write(
            "B/A/D values are in Angstrom/degrees; charges and spin populations in e."
        )

        if not self.settings.dias:
            self.report.footer("DIAS is disabled (dias false).")
            return

        self.report.section("DIAS")
        self.report.table_header(self.dias_columns)

        for index, frame in enumerate(self.frames):
            data = complex_data[index]
            self.log(
                f"[DIAS {index + 1}/{total}] frame {frame.index} "
                f"(step {data.step})"
            )
            fragment_energies: List[Optional[float]] = []
            for fragment in self.settings.fragments:
                energy = self._fragment_energy(fragment, frame)
                fragment_energies.append(energy)
                if energy is None:
                    self.log(f"    {fragment.name}: [ERROR]")
                else:
                    self.log(f"    {fragment.name}: {energy:.9f} Eh")
            row = self._dias_values(data, fragment_energies)
            self.report.table_row(self.dias_columns, row)

        self.report.write()
        self.report.write(
            "E(complex), E_fragN: Eh. Distorsion_fragN and E_Interaction: kcal/mol."
        )
        self.report.footer(
            "Distorsion_fragN = E_fragN(current frame) - eN; "
            "E_Interaction = E(complex) - sum(E_fragN)."
        )

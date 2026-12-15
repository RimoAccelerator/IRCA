"""Plain-text report writer."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

from .errors import SetupError


@dataclass
class Column:
    header: str
    width: int
    fmt: str = "{}"
    align: str = ">"

    def format(self, value) -> str:
        if value is None:
            text = "[ERROR]"
        elif isinstance(value, str):
            text = value
        else:
            text = self.fmt.format(value)
        if self.align == ">":
            return text.rjust(self.width)
        return text.ljust(self.width)


def make_column(
    header: str, fmt: str = "{}", minimum: int = 16, align: str = ">"
) -> Column:
    return Column(
        header=header,
        width=max(minimum, len(header) + 2),
        fmt=fmt,
        align=align,
    )


class ReportWriter:
    """Incremental report writer with aligned pipe-separated tables."""

    def __init__(self, path: Path):
        self.path = path
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            self._handle = path.open("w", encoding="utf-8", errors="replace")
        except OSError as exc:
            raise SetupError(f"Cannot write report file '{path}': {exc}") from exc

    def close(self) -> None:
        self._handle.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, traceback):
        self.close()
        return False

    def write(self, text: str = "") -> None:
        self._handle.write(text.rstrip("\n") + "\n")
        self._handle.flush()

    def rule(self, char: str = "=", width: int = 80) -> None:
        self.write(char * width)

    def section(self, title: str) -> None:
        self.write()
        self.rule()
        self.write(title)
        self.rule()

    def table_header(self, columns: Sequence[Column]) -> None:
        self.write(" | ".join(column.header.rjust(column.width) for column in columns))
        self.write("-+-".join("-" * column.width for column in columns))

    def table_row(self, columns: Sequence[Column], values: Sequence) -> None:
        if len(columns) != len(values):
            raise ValueError("Table column/value count mismatch.")
        self.write(" | ".join(column.format(value) for column, value in zip(columns, values)))

    def footer(self, text: str) -> None:
        self.write()
        self.rule("-")
        self.write(text)
        self.rule("-")

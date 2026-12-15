"""Exceptions and shared constants for IRCA."""

from __future__ import annotations

# Hartree -> kcal/mol (CODATA 2018)
HARTREE_TO_KCAL = 627.5094740631


class IRCAError(Exception):
    """Base class for all expected IRCA errors."""


class InputError(IRCAError):
    """The IRCA input file or its contents are invalid."""


class SetupError(IRCAError):
    """A required external file/executable is missing or unusable."""


class JobError(IRCAError):
    """A single ORCA/Multiwfn job failed.

    This exception is normally caught by the job driver so that the remaining
    jobs can continue.  It is not used for fatal setup problems.
    """

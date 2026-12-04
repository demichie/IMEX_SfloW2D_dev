"""Expand repository Fortran INCLUDEs for source-contract audits."""

import re
from pathlib import Path


INCLUDE = re.compile(r"""(?im)^[ \t]*include[ \t]+['"]([^'"]+)['"][ \t]*(?:!.*)?$""")


def expanded_source(path: Path) -> str:
    """Expand includes relative to the original Fortran compilation unit.

    Shared fragments use the owning source directory, not the directory of
    the most recently included fragment (e.g. state/inc/mixture_from_mass.inc
    includes inc/density_from_mass.inc). Repeated includes are intentional;
    reject only cycles in the active expansion chain.
    """
    source = path.resolve()
    source_dir = source.parent

    def expand(current, chain):
        if current in chain:
            raise ValueError("Cyclic Fortran INCLUDE: " + " -> ".join(map(str, (*chain, current))))
        text = current.read_text(encoding="utf-8")
        return INCLUDE.sub(
            lambda match: expand((source_dir / match[1]).resolve(), (*chain, current)),
            text,
        )

    return expand(source, ())

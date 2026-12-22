"""Expand repository Fortran INCLUDEs for source-contract audits."""

import re
from pathlib import Path


INCLUDE = re.compile(r"""(?im)^[ \t]*include[ \t]+['"]([^'"]+)['"][ \t]*(?:!.*)?$""")


def resolve_include(unit: Path, name: str) -> Path:
    """Search the compilation unit's directory, then shared rheology kernels."""
    local = unit.parent / name
    if not local.is_file() and unit.parent.parent.name == "rheology_laws":
        return (unit.parent.parent / "common" / name).resolve()
    return local.resolve()


def expanded_source(path: Path) -> str:
    """Expand includes relative to the original Fortran compilation unit.

    Shared fragments use the owning source directory, not the directory of
    the most recently included fragment (e.g. state/inc/mixture_from_mass.inc
    includes inc/density_from_mass.inc). Repeated includes are intentional;
    reject only cycles in the active expansion chain.
    """
    source = path.resolve()

    def expand(current, chain):
        if current in chain:
            raise ValueError("Cyclic Fortran INCLUDE: " + " -> ".join(map(str, (*chain, current))))
        text = current.read_text(encoding="utf-8")
        return INCLUDE.sub(
            lambda match: expand(resolve_include(source, match[1]), (*chain, current)),
            text,
        )

    return expand(source, ())

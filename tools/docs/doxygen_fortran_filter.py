"""Expose procedure parameters to Doxygen only through their header tags."""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'TESTS' / 'TEST_SOURCE_DOCUMENTATION'))
from check_documentation import END, START, TYPE_END, TYPE_START, statements, type_declaration


PROSE = re.compile(r'^([ \t]*)!>')


def filter_fortran(source):
    """Keep declaration prose in source, not a second API parameter section.

    Doxygen's Fortran scanner generates parameter documentation from comments
    preceding dummy declarations, even without an explicit @param tag.
    Demote procedure-local declaration comments only in the parser input.
    Preserve line positions, source code, procedure headers and member docs.
    """
    lines = source.splitlines(keepends=True)
    procedure_depth = 0
    type_depth = 0
    for first, _, statement in statements(lines):
        if START.match(statement):
            procedure_depth += 1
            continue
        end = END.match(statement)
        if end and end.group(1).lower() in ('function', 'subroutine'):
            procedure_depth -= 1
            continue
        if TYPE_START.match(statement):
            type_depth += 1
            continue
        if TYPE_END.match(statement):
            type_depth -= 1
            continue
        if procedure_depth <= 0 or type_depth or type_declaration(statement) is None:
            continue
        # Preserve text and column positions; only the documentation marker changes.
        previous = first - 1
        while previous >= 0 and PROSE.match(lines[previous]):
            lines[previous] = PROSE.sub(r'\1! ', lines[previous], count=1)
            previous -= 1
    return ''.join(lines)


def main():
    path = Path(sys.argv[1])
    source = path.read_text(encoding='utf-8')
    if path.suffix.lower() in ('.f90', '.f95'):
        source = filter_fortran(source)
    sys.stdout.write(source)


if __name__ == '__main__':
    main()

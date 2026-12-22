#!/usr/bin/env python3
"""Generate a Doxygen page for shared Fortran fragments, not standalone routines."""

import argparse
import html
import re
from collections import defaultdict
from pathlib import Path

from fortran_source import INCLUDE, resolve_include
from source_documentation import file_documentation


REPOSITORY = 'https://github.com/demichie/IMEX_SfloW2D_dev'


def build_page(repo, revision):
    """Use the actual INCLUDE graph and authoritative fragment headers."""
    if not re.fullmatch(r'[0-9a-f]{40}', revision):
        raise ValueError('revision must be a full Git commit SHA')
    repo = repo.resolve()
    src = repo / 'src'
    fragments = sorted(src.rglob('*.inc'))
    units = sorted(src.rglob('*.f90'))
    if not fragments or not units:
        raise ValueError('missing Fortran source units or shared fragments')
    owners = defaultdict(set)

    def visit(path, unit, chain):
        if path in chain:
            raise ValueError(f'cyclic INCLUDE: {path.relative_to(repo)}')
        for match in INCLUDE.finditer(path.read_text(encoding='utf-8')):
            included = resolve_include(unit, match.group(1))
            if not included.is_relative_to(src) or included.suffix != '.inc':
                raise ValueError(f'unsupported INCLUDE: {included}')
            owners[included].add(unit)
            visit(included, unit, (*chain, path))

    for unit in units:
        visit(unit, unit, ())
    if set(fragments) != set(owners):
        missing = sorted(str(path.relative_to(repo)) for path in set(fragments) - set(owners))
        raise ValueError(f'unreferenced shared fragments: {missing}')

    def link(path):
        name = path.relative_to(repo).as_posix()
        return f'[`{name}`]({REPOSITORY}/blob/{revision}/{name})'

    lines = ['# Shared Fortran include kernels {#shared_kernels}', '',
             'These fragments are compiled inside their owning Fortran units. They are',
             'not independent procedures or additional physical-law implementations.',
             'The descriptions below are taken directly from each source file header.',
             'Links refer to the exact documented source revision, including nested INCLUDEs.', '']
    for path in fragments:
        brief, details = file_documentation(path.read_text(encoding='utf-8'), path)
        name = path.relative_to(src).as_posix()
        lines.extend([f'## {name}', '', f'**Source:** {link(path)}', '',
                      '**Compilation units:** ' + ', '.join(link(unit) for unit in sorted(owners[path])), '',
                      # These are text nodes, not HTML attributes. In particular,
                      # Doxygen interprets #x27 in escaped apostrophes as a link.
                      html.escape(brief, quote=False), '', html.escape(details, quote=False), ''])
    return '\n'.join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repo', type=Path, default=Path('.'))
    parser.add_argument('--revision', required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    page = build_page(args.repo, args.revision)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(page, encoding='utf-8')
    print(f'Generated shared kernel reference: {args.output}')


if __name__ == '__main__':
    main()

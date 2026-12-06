"""Shared source-header and comment-only comparison contracts."""

import re
from pathlib import Path


DOC_LINE = re.compile(r"^[ \t]*!>[ \t]?(.*)$")
TAG = re.compile(r"^[ \t]*[@\\](file|brief|details|mainpage|param|returns?|note|author|date|section)\b(.*)$", re.I)
DIRECTIVE = re.compile(r"^[ \t]*(?:!\$|!DEC\$|!DIR\$|!GCC\$|#)", re.I)
C_TOKEN = re.compile(
    r'''(?P<literal>"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*')|(?P<comment>/\*.*?\*/|//[^\n]*)''',
    re.S)


def fortran_doc_blocks(lines):
    """Yield contiguous Doxygen blocks, without their Fortran comment prefix."""
    block = []
    for line in lines:
        match = DOC_LINE.match(line)
        if match:
            block.append(match.group(1))
        elif block:
            yield block
            block = []
    if block:
        yield block


def tags(block):
    """Collect explicit structural tags and their continuation text."""
    result = {}
    name = None
    for line in block:
        match = TAG.match(line)
        if match:
            name = match.group(1).lower()
            result.setdefault(name, []).append(match.group(2).strip())
        elif name:
            result[name][-1] += "\n" + line
    return {key: [value.strip() for value in values] for key, values in result.items()}


def file_documentation(source, path):
    """Return the leading, distinct file-level brief and details or raise ValueError."""
    path = Path(path)
    if path.suffix.lower() == '.c':
        match = re.match(r"\s*/\*\*(.*?)\*/", source, re.S)
        blocks = [] if match is None else [
            [re.sub(r"^[ \t]*\*[ \t]?", "", line) for line in match.group(1).splitlines()]]
    else:
        leading = []
        for line in source.splitlines():
            if line.strip() and not line.lstrip().startswith('!'):
                break
            leading.append(line)
        blocks = list(fortran_doc_blocks(leading))
    candidates = [data for block in blocks if 'file' in (data := tags(block))]
    if len(candidates) != 1 or candidates[0]['file'] != [path.name]:
        raise ValueError(f"expected one leading Doxygen @file {path.name} block")
    data = candidates[0]
    for name in ('brief', 'details'):
        if len(data.get(name, [])) != 1 or not data[name][0]:
            raise ValueError(f"file block requires one nonempty @{name}")
    return data['brief'][0], data['details'][0]


def entity_documentation(lines):
    """Exclude file and main-page blocks from the declaration's own documentation."""
    return '\n'.join(line for block in fortran_doc_blocks(lines)
                     if not {'file', 'mainpage'} & tags(block).keys() for line in block)


def scan_fortran_line(line, quote=None):
    """Return code and open character-literal state, respecting doubled quotes."""
    i = 0
    while i < len(line):
        c = line[i]
        if quote:
            if c == quote:
                if i + 1 < len(line) and line[i + 1] == quote:
                    i += 1
                else:
                    quote = None
        elif c in "\"'":
            quote = c
        elif c == '!':
            return line[:i], None
        i += 1
    return line, quote


def fortran_executable_lines(source):
    """Retain code, indentation, continued literals and directives; ignore comments."""
    result, quote = [], None
    for line in source.splitlines():
        if not line.strip():
            continue
        if DIRECTIVE.match(line):
            result.append(line.rstrip())
            continue
        if line.lstrip().startswith('!'):
            continue
        code, quote = scan_fortran_line(line, quote)
        if code.strip():
            result.append(code.rstrip())
        if not code.rstrip().endswith('&'):
            quote = None
    return result


def c_executable_lines(source):
    """Remove C comments without interpreting comment markers in literals."""
    def replace(match):
        if match.group('literal') is not None:
            return match.group()
        return ' ' + '\n' * match.group().count('\n')
    code = C_TOKEN.sub(replace, source)
    return [line.rstrip() for line in code.splitlines() if line.strip()]

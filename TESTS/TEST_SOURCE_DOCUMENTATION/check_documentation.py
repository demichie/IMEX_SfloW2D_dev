"""Check Doxygen coverage of production Fortran modules and procedures.

Run with Python 3; no compiler, Doxygen installation or third-party packages
are required. This is a signature/header consistency check, not a replacement
for Doxygen rendering or a scientific review of the descriptions.
"""
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools/docs"))
from fortran_source import expanded_source
from source_documentation import (
    c_executable_lines, entity_documentation, file_documentation,
    fortran_executable_lines, scan_fortran_line, tags,
)

START = re.compile(
    r'^\s*(?:(?:pure|elemental|recursive|impure)\s+'
    r'|(?:real|complex|integer|logical|character|double precision)'
    r'(?:\s*\([^)]*\))?\s+)*(subroutine|function)\s+(\w+)'
    r'\s*(?:\(([^)]*)\))?', re.I)
MODULE = re.compile(r'^\s*(module|program)\s+(\w+)\s*$', re.I)
END = re.compile(r'^\s*end\s*(subroutine|function|module|program)\b', re.I)

def code_part(line):
    """Remove a Fortran comment without removing exclamation marks in strings."""
    return scan_fortran_line(line)[0]


def split_list(text):
    """Split comma-separated declarations without splitting nested expressions."""
    items, start, depth = [], 0, 0
    for match in re.finditer(r'''\'(?:[^\']|\'\')*\'|"(?:[^"]|"")*"|[(),\[\]]''', text):
        token = match.group()
        if token in ('(', '['):
            depth += 1
        elif token in (')', ']'):
            depth -= 1
        elif token == ',' and depth == 0:
            items.append(text[start:match.start()].strip())
            start = match.end()
    items.append(text[start:].strip())
    return [i for i in items if i]


def statements(lines):
    """Join continued free-form statements and retain their source locations."""
    pending, start = '', 0
    for i, line in enumerate(lines):
        code = code_part(line).strip()
        if not code:
            continue
        if not pending:
            start = i
        pending += ' ' + code.lstrip('&').rstrip('&').strip()
        if code.endswith('&'):
            continue
        yield start, i, pending.strip()
        pending = ''
    assert not pending, 'Unterminated continuation'

TYPE_DECLARATION = re.compile(
    r'^(?:(?:real|complex|integer|logical|character|double\s+precision)\b'
    r'|(?:type|class|procedure)\s*\()', re.I)
DECLARATION_TOKEN = re.compile(r'''\'(?:[^\']|\'\')*\'|"(?:[^"]|"")*"|::|[()\[\]]''')


def type_declaration(statement):
    """Split a type declaration at its outer separator, not an array constructor."""
    if not TYPE_DECLARATION.match(statement):
        return None
    depth = 0
    for match in DECLARATION_TOKEN.finditer(statement):
        token = match.group()
        if token in ('(', '['):
            depth += 1
        elif token in (')', ']'):
            depth -= 1
        elif token == '::' and depth == 0:
            return statement[:match.start()], statement[match.end():]
    return None


def entities(path):
    """Collect procedure/module headers and declared dummy-argument directions."""
    lines = expanded_source(path).splitlines()
    found, stack = [], []
    for first, last, statement in statements(lines):
        match = START.match(statement) or MODULE.match(statement)
        if match:
            kind, name = match.group(1).lower(), match.group(2)
            args = []
            if kind in ('subroutine', 'function') and match.group(3):
                args = split_list(match.group(3))
            begin = first
            while begin and (not lines[begin-1].strip()
                             or lines[begin-1].lstrip().startswith('!')):
                begin -= 1
            entity = dict(kind=kind, name=name, args=args, start=first,
                          header_start=begin, end=None, intents={},
                          declarations={}, declaration_comments={},
                          declaration_counts={}, header=lines[begin:first])
            found.append(entity)
            stack.append(entity)
        elif END.match(statement):
            kind = END.match(statement).group(1).lower()
            assert stack and stack[-1]['kind'] == kind, (path, first, stack)
            stack.pop()['end'] = last
        elif stack:
            declaration = type_declaration(statement)
            if declaration is None:
                continue
            attributes, variables = declaration
            intent = re.search(r'\bintent\s*\(\s*(inout|out|in)\s*\)',
                               attributes, re.I)
            dummy_names = {arg.lower() for arg in stack[-1]['args']}
            declared = split_list(variables)
            preceding = lines[first-1] if first else ''
            indentation = lines[first][:len(lines[first]) - len(lines[first].lstrip())]
            documented = bool(re.fullmatch(re.escape(indentation) + r'!>\s+\S.*', preceding))
            for variable in declared:
                name_match = re.match(r'(\w+)', variable)
                if name_match and name_match.group(1).lower() in dummy_names:
                    name = name_match.group(1).lower()
                    stack[-1]['declarations'][name] = statement
                    stack[-1]['declaration_comments'][name] = documented
                    stack[-1]['declaration_counts'][name] = len(declared)
                    if intent:
                        stack[-1]['intents'][name] = intent.group(1).lower()
    assert not stack, (path, stack)
    return found


# These expressions deliberately cover the project's free-form declarations,
# including continued signatures, internal procedures and interface prototypes.
TYPE_START = re.compile(r'^\s*type(?:\s*,[^:]*::\s*|\s*::\s*|\s+)(\w+)\s*$', re.I)
TYPE_END = re.compile(r'^\s*end\s*type\b', re.I)


def validate_derived_types(path):
    """Check each derived type and its individually documented components."""
    lines = path.read_text().splitlines()
    problems, count, fields = [], 0, 0
    inside, bindings = None, False
    for first, last, statement in statements(lines):
        start = TYPE_START.match(statement)
        if start:
            if inside is not None:
                problems.append(f"{inside}: nested type declaration at {first+1}")
            inside, bindings = start.group(1), False
            count += 1
            begin = first
            while begin and (not lines[begin-1].strip()
                             or lines[begin-1].lstrip().startswith('!')):
                begin -= 1
            if not BRIEF.search("\n".join(lines[begin:first])):
                problems.append(f"{inside}:{first+1}: missing derived-type Doxygen brief")
            continue
        if inside is None:
            continue
        if TYPE_END.match(statement):
            inside = None
            continue
        if statement.upper() == 'CONTAINS':
            bindings = True
        if bindings:
            continue
        declaration = type_declaration(statement)
        if declaration is None:
            continue
        _, variables = declaration
        declared = split_list(variables)
        fields += len(declared)
        if len(declared) != 1:
            problems.append(f"{inside}:{first+1}: components share a declaration: {variables.strip()}")
        preceding = lines[first-1] if first else ''
        indentation = lines[first][:len(lines[first]) - len(lines[first].lstrip())]
        if not re.fullmatch(re.escape(indentation) + r'!>\s+\S.*', preceding):
            problems.append(f"{inside}:{first+1}: missing immediately preceding Doxygen component comment: "
                            f"{variables.strip()}")
    if inside is not None:
        problems.append(f"{inside}: unterminated derived type")
    return problems, count, fields


PARAM = re.compile(
    r"[\\@]param[ \t]*\[(in(?:[ \t]*,?[ \t]*out)?|out)\]"
    r"[ \t]+(\w+)[ \t]+(\S.*)", re.I)
BRIEF = re.compile(r"[\\@]brief[ \t]+\S", re.I)
RETURN = re.compile(r"[\\@]returns?[ \t]+\S", re.I)


def validate_header(entity):
    """Return signature/header discrepancies, without modifying the source."""
    header = entity_documentation(entity["header"])
    errors = []
    if not BRIEF.search(header):
        errors.append("missing Doxygen brief")
    if not any(tags(header.splitlines()).get("details", [])):
        errors.append("missing nonempty Doxygen details")
    params = {}
    for direction, name, _description in PARAM.findall(header):
        name = name.lower()
        if name in params:
            errors.append(f"duplicate parameter documentation: {name}")
        params[name] = re.sub(r"[\s,]", "", direction.lower())
    expected = {arg.lower() for arg in entity["args"]}
    for name in sorted(expected - params.keys()):
        errors.append(f"undocumented parameter: {name}")
    for name in sorted(params.keys() - expected):
        errors.append(f"documented parameter absent from signature: {name}")
    for name, intent in entity["intents"].items():
        if name in params and params[name] != intent:
            errors.append(f"{name}: documented {params[name]}, declared INTENT({intent})")
    if entity["kind"] == "function" and not RETURN.search(header):
        errors.append("missing function return documentation")
    return errors


def validate_dummy_declarations(entity):
    """Require one documented declaration per dummy argument."""
    errors = []
    for arg in entity["args"]:
        name = arg.lower()
        if name not in entity["declarations"]:
            errors.append(f"{name}: missing individual dummy declaration")
            continue
        if entity["declaration_counts"][name] != 1:
            errors.append(f"{name}: dummy argument shares a declaration")
        if not entity["declaration_comments"][name]:
            errors.append(f"{name}: missing immediately preceding Doxygen declaration comment")
    return errors


def executable_lines(source):
    """Retain the Fortran comment-only comparison contract."""
    return fortran_executable_lines(source)


def main():
    import argparse
    from collections import Counter
    import subprocess

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--source-dir", type=Path,
        default=Path(__file__).resolve().parents[2] / "src",
        help="production Fortran source directory (default: repository src)")
    cli.add_argument(
        "--check-against-git", metavar="REF",
        help="also require the source inventory, executable lines and directives to match a Git revision")
    args = cli.parse_args()
    source_dir = args.source_dir.resolve()
    paths = sorted(source_dir.rglob("*.f90"))
    if not paths:
        cli.error(f"no .f90 sources found in {source_dir}")

    fragments = sorted(source_dir.rglob("*.inc"))
    c_sources = sorted(source_dir.rglob("*.c"))
    all_sources = paths + fragments + c_sources

    counts = Counter()
    errors = []
    for path in all_sources:
        try:
            file_documentation(path.read_text(encoding="utf-8"), path)
        except ValueError as exc:
            errors.append(f"{path.relative_to(source_dir)}: {exc}")

    for path in paths:
        type_problems, ntypes, nfields = validate_derived_types(path)
        counts["type"] += ntypes
        counts["documented fields"] += nfields
        errors.extend(f"{path.name}: {message}" for message in type_problems)
        for entity in entities(path):
            counts[entity["kind"]] += 1
            problems = validate_header(entity)
            # Every production Fortran procedure follows the declaration-level contract.
            problems.extend(validate_dummy_declarations(entity))
            counts['documented dummy arguments'] += len(entity['args'])
            for message in problems:
                errors.append(f"{path.name}:{entity['start']+1}: {entity['name']}: {message}")

    if args.check_against_git:
        repo = source_dir.parent
        source_prefix = source_dir.relative_to(repo).as_posix()
        reference_paths = set(subprocess.check_output(
            ["git", "-C", str(repo), "ls-tree", "-r", "--name-only",
             args.check_against_git, "--", source_prefix], text=True).splitlines())
        reference_paths = {name for name in reference_paths
                           if Path(name).suffix in (".f90", ".inc", ".c")}
        current_paths = {path.relative_to(repo).as_posix(): path for path in all_sources}
        for name in sorted(reference_paths - current_paths.keys()):
            errors.append(f"{name}: source missing from working tree")
        for name in sorted(current_paths.keys() - reference_paths):
            errors.append(f"{name}: source absent from comparison revision")
        for name in sorted(reference_paths & current_paths.keys()):
            path = current_paths[name]
            reference = subprocess.check_output(
                ["git", "-C", str(repo), "show", f"{args.check_against_git}:{name}"],
                text=True)
            compare = c_executable_lines if path.suffix == ".c" else executable_lines
            if compare(reference) != compare(path.read_text(encoding="utf-8")):
                errors.append(f"{name}: executable code/directives differ from {args.check_against_git}")

    if errors:
        print("\n".join(errors))
        return 1
    summary = ", ".join(f"{count} {kind}{'s' if count != 1 else ''}"
                        for kind, count in sorted(counts.items()))
    print(f"PASS: {len(paths)} Fortran source files, {summary}, "
          f"{len(fragments)} include fragments, {len(c_sources)} C source files")
    if args.check_against_git:
        print(f"PASS: executable code and directives unchanged from {args.check_against_git}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Render the maintained development inventory as a deterministic SVG."""

import argparse
import json
from collections import Counter
from html import escape
from pathlib import Path


STATES = {
    'completed': ('Completed', '#27873f'),
    'next': ('Next', '#286eb4'),
    'in_progress': ('In progress', '#167d9a'),
    'validation': ('Validation pending', '#a16b20'),
    'planned': ('Planned', '#41464f'),
    'suspended': ('Suspended (excluded)', '#72568c'),
}


def load_inventory(path):
    """Check IDs, states and the source documents referenced by the inventory."""
    data = json.loads(path.read_text(encoding='utf-8'))
    sources, groups = data['sources'], data['groups']
    for key, target in sources.items():
        if not (path.parent / target.split('#', 1)[0]).is_file():
            raise ValueError(f'Unknown source document: {key}: {target}')
    ids, names = set(), set()
    if not groups:
        raise ValueError('Empty development inventory')
    for group in groups:
        name, items = group['name'], group['items']
        if not name or name in names or not items:
            raise ValueError(f'Invalid or repeated group: {name}')
        names.add(name)
        for item in items:
            ident, label, state, source = item
            if not ident or ident in ids or not label or state not in STATES or source not in sources:
                raise ValueError(f'Invalid or repeated milestone: {item}')
            ids.add(ident)
    if not any(item[2] != 'suspended' for group in groups for item in group['items']):
        raise ValueError('No active milestones')
    return groups


def partition(values, rect):
    """Recursively divide a rectangle in proportion to positive weights."""
    if len(values) == 1:
        yield rect
        return
    x, y, w, h = rect
    total = sum(values)
    cut = min(range(1, len(values)), key=lambda i: abs(sum(values[:i]) - total / 2))
    ratio = sum(values[:cut]) / total
    if w >= h:
        first, second = (x, y, w * ratio, h), (x + w * ratio, y, w * (1 - ratio), h)
    else:
        first, second = (x, y, w, h * ratio), (x, y + h * ratio, w, h * (1 - ratio))
    yield from partition(values[:cut], first)
    yield from partition(values[cut:], second)


def render(groups):
    """One rectangle per milestone; group area is weighted by milestone count."""
    counts = Counter(item[2] for group in groups for item in group['items'])
    active = sum(counts.values()) - counts['suspended']
    done = counts['completed']
    summary = f'{done}/{active} active milestones completed ({100 * done / active:.1f}%)'
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 670" role="img" '
             'aria-labelledby="title desc" font-family="Arial, sans-serif">',
             '<title id="title">IMEX-SfloW2D development progress</title>',
             f'<desc id="desc">{summary}. Each tile is one milestone. '
             'Suspended research is excluded from completion. Milestones are not effort estimates.</desc>',
             '<rect width="1200" height="670" rx="8" fill="#17191e"/>']

    def text(x, y, value, size=14, color='#f4f4f5', weight='normal'):
        parts.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{color}" '
                     f'font-weight="{weight}">{escape(value)}</text>')

    def box(x, y, w, h, color):
        parts.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{max(0, w):.2f}" '
                     f'height="{max(0, h):.2f}" fill="{color}"/>')

    text(18, 30, 'IMEX-SfloW2D | Development progress', 24, weight='bold')
    text(18, 55, summary, 17)
    text(18, 75, 'Implemented scope, scientific validation and planned development', 12, '#b9c0ca')
    for group, (x, y, w, h) in zip(groups, partition([len(g['items']) for g in groups], (16, 86, 1168, 504))):
        box(x + 1, y + 1, w - 2, h - 2, '#101216')
        complete = sum(item[2] == 'completed' for item in group['items'])
        total = sum(item[2] != 'suspended' for item in group['items'])
        heading = f"{group['name']}  {complete}/{total}"
        font = min(15, max(8, int((w - 10) / (len(heading) * 0.58))))
        text(x + 6, y + 16, heading, font, weight='bold')
        for item, (cx, cy, cw, ch) in zip(group['items'], partition([1] * len(group['items']),
                                                          (x + 3, y + 23, w - 6, h - 26))):
            ident, label, state, _ = item
            title = f'{ident}: {label} — {STATES[state][0]}'
            parts.append(f'<g><title>{escape(title)}</title>')
            box(cx + 0.6, cy + 0.6, cw - 1.2, ch - 1.2, STATES[state][1])
            if cw >= len(ident) * 7 + 7 and ch >= 20:
                text(cx + 4, cy + 15, ident, 11)
            parts.append('</g>')
    x = 18
    for state, (label, color) in STATES.items():
        box(x, 606, 13, 13, color)
        text(x + 19, 617, f'{label} ({counts[state]})', 13)
        x += [160, 115, 145, 210, 135, 0][list(STATES).index(state)]
    text(18, 650, 'Equal milestone counts, not estimated effort or readiness for production. See the roadmap inventory.',
         13, '#b9c0ca')
    parts.append('</svg>')
    return '\n'.join(parts) + '\n'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inventory', type=Path, default=Path('docs/development-progress.json'))
    parser.add_argument('--output', type=Path, default=Path('docs/development-progress.svg'))
    args = parser.parse_args()
    svg = render(load_inventory(args.inventory))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(svg, encoding='utf-8')


if __name__ == '__main__':
    main()

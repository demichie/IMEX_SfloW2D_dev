"""Check progress inventory validation and deterministic SVG rendering."""

import json
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from build_development_progress import load_inventory, partition, render, render_page, write_site_progress


class DevelopmentProgressTests(unittest.TestCase):
    def setUp(self):
        self.data = {
            'sources': {'ref': 'reference.md'},
            'groups': [{'name': 'Core & state', 'items': [
                ['A01', 'Done', 'completed', 'ref'],
                ['A02', 'Pending <check>', 'validation', 'ref'],
                ['A03', 'Research', 'suspended', 'ref'],
            ]}],
        }
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name) / 'inventory.json'
        self.path.with_name('reference.md').write_text('# Reference\n')

    def load(self):
        self.path.write_text(json.dumps(self.data))
        return load_inventory(self.path)

    def test_svg_counts_and_escaping(self):
        groups = self.load()['groups']
        svg = render(groups)
        self.assertEqual(svg, render(groups))
        root = ET.fromstring(svg)
        self.assertEqual(len(root.findall('.//{http://www.w3.org/2000/svg}g')), 3)
        self.assertIn('1/2 active milestones completed (50.0%)', svg)
        self.assertIn('Core &amp; state', svg)
        self.assertIn('Pending &lt;check&gt;', svg)

    def test_reject_duplicate_ids_invalid_states_and_unknown_sources(self):
        items = self.data['groups'][0]['items']
        for invalid in (['A01', 'Duplicate', 'planned', 'ref'],
                        ['A04', 'Bad state', 'finished', 'ref'],
                        ['A04', 'Bad source', 'planned', 'missing']):
            with self.subTest(invalid=invalid):
                items.append(invalid)
                with self.assertRaises(ValueError):
                    self.load()
                items.pop()
        self.data['sources']['ref'] = 'missing.md'
        with self.assertRaises(ValueError):
            self.load()

    def test_page_and_map_share_inventory(self):
        data = self.load()
        docs = self.path.parent / 'site'
        write_site_progress(self.path, docs, 'abc123', 'owner/repo')
        page = (docs / 'development-progress.md').read_text(encoding='utf-8')
        svg = (docs / 'assets/images/development-progress.svg').read_text(encoding='utf-8')
        self.assertEqual(page, render_page(data, 'abc123', 'owner/repo'))
        self.assertEqual(svg, render(data['groups']))
        self.assertIn('1/2 active milestones completed (50.0%)', page)
        self.assertIn('| Core &amp; state | 1 | 2 | 50.0% |', page)
        self.assertIn('https://github.com/owner/repo/blob/abc123/docs/reference.md', page)
        for ident, _, _, _ in data['groups'][0]['items']:
            self.assertEqual(page.count(f'| {ident} |'), 1)
        self.assertIn('Pending &lt;check&gt;', page)
        self.assertIn('Suspended (excluded)', page)

    def test_partition_weights(self):
        rectangles = list(partition([1, 2, 3], (0, 0, 60, 30)))
        for weight, (_, _, w, h) in zip([1, 2, 3], rectangles):
            self.assertAlmostEqual(w * h, weight * 300)


if __name__ == '__main__':
    unittest.main()

"""Exercise the shared source-documentation and comparison contracts."""

import tempfile
import unittest
from pathlib import Path

from build_shared_kernel_reference import build_page
from source_documentation import (
    c_executable_lines, entity_documentation, file_documentation,
    fortran_executable_lines,
)


class SourceDocumentationTests(unittest.TestCase):
    def test_file_and_entity_are_distinct(self):
        source = ('!> @file sample.f90\n!> @brief File purpose.\n'
                  '!> @details File responsibility.\n\n'
                  '!> @brief Module purpose.\n!> @details Module responsibility.\n'
                  'MODULE sample\nEND MODULE sample\n')
        self.assertEqual(file_documentation(source, 'sample.f90'),
                         ('File purpose.', 'File responsibility.'))
        header = entity_documentation(source.splitlines()[:-2])
        self.assertIn('@details Module responsibility.', header)
        self.assertNotIn('File responsibility.', header)
        self.assertEqual(entity_documentation(source.splitlines()[:3]), '')

    def test_file_requires_its_own_details(self):
        source = ('!> @file sample.f90\n!> @brief File.\n\n'
                  '!> @details Module.\nMODULE sample\n')
        with self.assertRaisesRegex(ValueError, 'details'):
            file_documentation(source, 'sample.f90')
        with self.assertRaisesRegex(ValueError, 'leading'):
            file_documentation('MODULE sample\n' + source, 'sample.f90')

    def test_c_file_header(self):
        source = '/**\n * @file output.c\n * @brief Output.\n * @details POSIX helper.\n */\nint x;\n'
        self.assertEqual(file_documentation(source, 'output.c'), ('Output.', 'POSIX helper.'))

    def test_fortran_comments_and_continued_literals(self):
        old = "    x = 'a&\n        &!b'\n    !$OMP DO\n    n = 1\n"
        new = "! Documentation\n    x = 'a&\n! Continuation comment\n        &!b'\n    !$OMP DO\n    n = 1 !< Count\n"
        self.assertEqual(fortran_executable_lines(old), fortran_executable_lines(new))
        for changed in (new.replace('!b', '!c'), new.replace('!$OMP DO', '!$OMP SIMD'),
                        new.replace('    n = 1', '        n = 1')):
            self.assertNotEqual(fortran_executable_lines(old), fortran_executable_lines(changed))

    def test_c_comments_and_literals(self):
        old = 'char *p = "/* literal */ // text";\nint x = 1;\n'
        new = '/** Docs. */\n' + old.replace('int x = 1;', 'int x = 1; // count')
        self.assertEqual(c_executable_lines(old), c_executable_lines(new))
        self.assertNotEqual(c_executable_lines(old), c_executable_lines(new.replace('text', 'other')))
        self.assertNotEqual(c_executable_lines('int/**/x;'), c_executable_lines('intx;'))

    def test_shared_kernel_prose_escaping(self):
        with tempfile.TemporaryDirectory() as temporary:
            repo = Path(temporary)
            src = repo / 'src'
            src.mkdir()
            (src / 'owner.f90').write_text("INCLUDE 'sample.inc'\n")
            (src / 'sample.inc').write_text(
                "!> @file sample.inc\n"
                "!> @brief Recover the carrier's density.\n"
                "!> @details Use the caller's state and the field's dimensions;\n"
                ' !> retain "wet" when 0 < h & h > 0.\nx = 1\n')
            page = build_page(repo, 'a' * 40)
            self.assertIn("Recover the carrier's density.", page)
            self.assertIn("Use the caller's state and the field's dimensions;", page)
            self.assertIn('retain "wet" when 0 &lt; h &amp; h &gt; 0.', page)
            self.assertNotIn('&#x27;', page)
            self.assertNotIn('&quot;', page)

    def test_shared_kernel_page_and_nested_owners(self):
        with tempfile.TemporaryDirectory() as temporary:
            repo = Path(temporary)
            src = repo / 'src'
            (src / 'inc').mkdir(parents=True)
            (src / 'owner.f90').write_text("INCLUDE 'inc/a.inc'\n")
            (src / 'second.f90').write_text("INCLUDE 'inc/b.inc'\n")
            (src / 'inc/a.inc').write_text(
                "!> @file a.inc\n!> @brief A.\n!> @details Shared A.\nINCLUDE 'inc/b.inc'\n")
            (src / 'inc/b.inc').write_text(
                '!> @file b.inc\n!> @brief B.\n!> @details Shared B.\nx = 1\n')
            sha = 'a' * 40
            page = build_page(repo, sha)
            self.assertIn('{#shared_kernels}', page)
            self.assertIn('Shared A.', page)
            b = page.split('## inc/b.inc', 1)[1]
            self.assertIn(f'/blob/{sha}/src/owner.f90', b)
            self.assertIn(f'/blob/{sha}/src/second.f90', b)
            (src / 'inc/b.inc').write_text("INCLUDE 'inc/a.inc'\n")
            with self.assertRaisesRegex(ValueError, 'cyclic INCLUDE'):
                build_page(repo, sha)


if __name__ == '__main__':
    unittest.main()

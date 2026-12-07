"""Exercise the shared source-documentation and comparison contracts."""

import importlib.util
import tempfile
import unittest
from pathlib import Path

from build_shared_kernel_reference import build_page
from source_documentation import (
    c_executable_lines, entity_documentation, file_documentation,
    fortran_executable_lines,
)


class SourceDocumentationTests(unittest.TestCase):
    def test_dummy_declarations_in_shared_include(self):
        checker_path = (Path(__file__).resolve().parents[2] / 'TESTS' /
                        'TEST_SOURCE_DOCUMENTATION' / 'check_documentation.py')
        spec = importlib.util.spec_from_file_location('check_documentation', checker_path)
        checker = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(checker)
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            owner = root / 'owner.f90'
            include = root / 'args.inc'
            owner.write_text('SUBROUTINE sample(a,b,c)\n'
                             "    INCLUDE 'args.inc'\n"
                             'END SUBROUTINE sample\n')
            valid = ('    !> Input value.\n'
                     '    REAL, INTENT(IN) :: a\n\n'
                     '    !> First output value.\n'
                     '    REAL, INTENT(OUT) :: b\n\n'
                     '    !> Second output value.\n'
                     '    REAL, INTENT(OUT) :: c\n')
            include.write_text(valid)
            self.assertEqual(checker.validate_dummy_declarations(checker.entities(owner)[0]), [])
            # Typed array constructors and literals are executable expressions,
            # not declarations of the dummy arguments passed to a call.
            for executable in (
                    '    CALL consume([REAL::],a,b, &\n'
                    '        [REAL::],c)\n',
                    '    b = SUM([REAL:: a,c])\n',
                    '    CALL consume("::",a,b,c)\n',
                    '    real = SUM([REAL:: a,c])\n',
                    '    real = values(::2)\n',
                    '    real = "::"\n'):
                with self.subTest(executable=executable):
                    include.write_text(valid + executable)
                    self.assertEqual(
                        checker.validate_dummy_declarations(checker.entities(owner)[0]), [])
            include.write_text(valid.replace('    !> First output value.\n', ''))
            self.assertEqual(checker.validate_dummy_declarations(checker.entities(owner)[0]),
                             ['b: missing immediately preceding Doxygen declaration comment'])
            include.write_text(valid.split('    !> Second output value.')[0].replace(':: b', ':: b,c'))
            self.assertEqual(checker.validate_dummy_declarations(checker.entities(owner)[0]),
                             ['b: dummy argument shares a declaration',
                              'c: dummy argument shares a declaration'])

    def test_individual_derived_type_components(self):
        checker_path = (Path(__file__).resolve().parents[2] / 'TESTS' /
                        'TEST_SOURCE_DOCUMENTATION' / 'check_documentation.py')
        spec = importlib.util.spec_from_file_location('check_documentation', checker_path)
        checker = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(checker)
        with tempfile.TemporaryDirectory() as temporary:
            owner = Path(temporary) / 'owner.f90'
            valid = ('    !> @brief A documented type.\n'
                     '    TYPE sample\n'
                     '        !> Component initialized by a typed array constructor.\n'
                     '        REAL :: values(2) = [REAL :: 1.0, 2.0]\n'
                     '        !> A character component.\n'
                     '        CHARACTER(8) :: label = "a,b"\n'
                     '        !> A continued component declaration.\n'
                     '        INTEGER, ALLOCATABLE :: &\n'
                     '            indices(:)\n'
                     '    CONTAINS\n'
                     '        PROCEDURE :: reset\n'
                     '    END TYPE sample\n')
            for header in ('TYPE sample', 'TYPE :: sample', 'TYPE, PUBLIC :: sample'):
                with self.subTest(header=header):
                    owner.write_text(valid.replace('TYPE sample\n', header+'\n', 1))
                    self.assertEqual(checker.validate_derived_types(owner), ([], 1, 3))
            owner.write_text(valid.replace('INTEGER, ALLOCATABLE :: &\n            indices(:)',
                                           'INTEGER, ALLOCATABLE :: indices(:), other(:)'))
            errors, count, fields = checker.validate_derived_types(owner)
            self.assertEqual((count, fields, len(errors)), (1, 4, 1))
            self.assertIn('components share a declaration', errors[0])
            for changed in (
                    valid.replace('        !> A character component.\n', ''),
                    valid.replace('        !> A character component.\n',
                                  '        !> A character component.\n\n'),
                    valid.replace('        !> A character component.\n', '').replace(
                        'label = "a,b"', 'label = "a,b" !< Label')):
                with self.subTest(changed=changed):
                    owner.write_text(changed)
                    errors, count, fields = checker.validate_derived_types(owner)
                    self.assertEqual((count, fields, len(errors)), (1, 3, 1))
                    self.assertIn('missing immediately preceding', errors[0])
            owner.write_text(valid.replace('    !> @brief A documented type.\n', ''))
            errors, _, _ = checker.validate_derived_types(owner)
            self.assertIn('missing derived-type Doxygen brief', errors[0])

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

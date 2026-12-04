"""Regression tests for the shared Fortran source expansion."""

import tempfile
import unittest
from pathlib import Path

from fortran_source import expanded_source


class FortranSourceTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        (self.root / "inc").mkdir()

    def write(self, name, text):
        path = self.root / name
        path.write_text(text, encoding="utf-8")
        return path

    def test_nested_and_repeated_includes_use_compilation_unit_directory(self):
        source = self.write("state.f90", "INCLUDE 'inc/mixture.inc'\nINCLUDE 'inc/mixture.inc'\n")
        self.write("inc/mixture.inc", '  include "inc/density.inc" ! shared kernel\n')
        self.write("inc/density.inc", "rho = 1.0\n")
        self.assertEqual(expanded_source(source).count("rho = 1.0"), 2)
        self.assertNotIn("include", expanded_source(source).lower())

    def test_missing_include_fails(self):
        source = self.write("state.f90", "INCLUDE 'inc/missing.inc'\n")
        with self.assertRaises(FileNotFoundError):
            expanded_source(source)

    def test_cycle_fails(self):
        source = self.write("state.f90", "INCLUDE 'inc/a.inc'\n")
        self.write("inc/a.inc", "INCLUDE 'inc/b.inc'\n")
        self.write("inc/b.inc", "INCLUDE 'inc/a.inc'\n")
        with self.assertRaisesRegex(ValueError, "Cyclic Fortran INCLUDE"):
            expanded_source(source)

    def test_comment_is_not_an_include(self):
        source = self.write("state.f90", "! INCLUDE 'inc/missing.inc'\n")
        self.assertEqual(expanded_source(source), source.read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()

"""Focused checks of audit parsing and evidence classification, not model physics."""

import json
from pathlib import Path
import re
import subprocess
import tempfile
import unittest

from capture_solver import digest, fortran_float
from run_acceptance import compare_threads, execute, overlay_worktree


class AuditToolsTests(unittest.TestCase):
    def test_numeric_and_physics_module_boundaries(self):
        repo = Path(__file__).resolve().parents[2]
        orchestration_paths = [
            *(repo / "src/numerics").rglob("*.f90"),
            *(repo / "src/spatial").rglob("*.f90"),
        ]
        physical_law_module = re.compile(
            r"^\s*use\s+(rheology(?:_[a-z0-9]+)*_2d|"
            r"(?:thermal|pore_pressure|mass_exchange)_laws_2d)"
            r"\b([^\n]*)",
            re.IGNORECASE | re.MULTILINE,
        )
        # Only the two time integrators use the common drag guards.
        # Neither may import an individual model or its rate evaluators.
        common_configuration = {"rheology_parameters_2d": {"rheology_config_type"}}
        drag_guards = {"stop_radial_drag", "constant_drag"}
        executor_interfaces = {
            "rheology_2d": drag_guards,
            "thermal_laws_2d": {"eval_lava_thermal_rate"},
        }
        numerical_module = re.compile(
            r"^\s*use\s+(?:time_integration_2d|nonlinear_solver_2d|"
            r"(?:spatial_operator|hyperbolic|reconstruction|pccu)_2d)\b",
            re.IGNORECASE | re.MULTILINE,
        )

        for path in orchestration_paths:
            source = re.sub(r"&\s*\n\s*&?", " ", path.read_text())
            allowed = dict(common_configuration)
            if path == repo / "src/numerics/lie_source_executor_2d.f90":
                allowed.update(executor_interfaces)
            elif path == repo / "src/numerics/nonlinear_solver_2d.f90":
                allowed["rheology_2d"] = drag_guards
            for module, rest in physical_law_module.findall(source):
                match = re.fullmatch(r"\s*,\s*only\s*:\s*(.*?)\s*", rest,
                                     re.IGNORECASE)
                names = {name.strip().lower() for name in match[1].split(",")} if match else set()
                self.assertTrue(
                    names and names <= allowed.get(module.lower(), set()),
                    f"{path.relative_to(repo)} imports unapproved physical interface: {module} {rest}",
                )

        physics_law_paths = [
            *(repo / "src/physics/rheology_laws").rglob("*.f90"),
            *(repo / "src/physics").glob("*_laws_2d.f90"),
        ]
        for path in physics_law_paths:
            self.assertIsNone(
                numerical_module.search(path.read_text()),
                f"{path.relative_to(repo)} must not depend on numerical or spatial orchestration",
            )

        allowed_spatial_equation_apis = {
            "eval_hydrostatic_coefficient",
            "eval_inertial_flux",
            "eval_local_speeds_direction",
            "eval_boundary_injection_explicit",
        }
        spatial_equation_use = re.compile(
            r"^\s*use\s+equation_terms_2d\s*,\s*only\s*:\s*([^\n&]+)",
            re.IGNORECASE | re.MULTILINE,
        )
        for path in (repo / "src/spatial").rglob("*.f90"):
            source = path.read_text()
            for imported_names in spatial_equation_use.findall(source):
                names = {name.strip().lower() for name in imported_names.split(",")}
                self.assertTrue(
                    names <= {name.lower() for name in allowed_spatial_equation_apis},
                    f"{path.relative_to(repo)} imports an unapproved equation API: {names}",
                )

    def test_fortran_exponents(self):
        self.assertEqual(fortran_float("0.987774513049-133"), 0.987774513049e-133)
        self.assertEqual(fortran_float(b"-0.322725514122-157"), -0.322725514122e-157)
        self.assertEqual(fortran_float("2.5D+03"), 2500.0)
        self.assertEqual(fortran_float("0.0"), 0.0)
        with self.assertRaises(ValueError):
            fortran_float("1-3")

    @staticmethod
    def pair():
        return [
            {"profile": "strict", "test": "case", "outer_threads": threads,
             "status": "pass", "calls": [{"returncode": 0, "actual_threads": threads,
                 "files": {"case_0001.q_2d": {"sha256": "same"}}}]}
            for threads in (1, 4)]

    def test_actual_thread_evidence_required(self):
        values = self.pair()
        self.assertEqual(compare_threads(values)[0]["status"], "pass")
        values[1]["calls"][0]["actual_threads"] = 1
        self.assertEqual(compare_threads(values)[0]["status"], "fail")

    def test_empty_or_different_outputs_do_not_pass(self):
        values = self.pair()
        values[1]["calls"][0]["files"]["case_0001.q_2d"]["sha256"] = "different"
        self.assertEqual(compare_threads(values)[0]["status"], "fail")
        for value in values:
            value["calls"][0]["files"] = {}
        self.assertEqual(compare_threads(values)[0]["status"], "fail")

    def test_failed_preflight_calls_are_excluded_from_thread_comparison(self):
        values = self.pair()
        for value in values:
            value["calls"].append({"returncode": 2, "actual_threads": None, "files": {}})
        self.assertEqual(compare_threads(values)[0]["status"], "pass")

    def test_failed_trajectory_is_not_equivalence(self):
        values = self.pair()
        values[1]["status"] = "fail"
        self.assertEqual(compare_threads(values)[0]["status"], "not_completed")

    def test_command_log_and_nonzero_exit(self):
        import os
        import sys
        with tempfile.TemporaryDirectory(prefix="imex-audit-test-") as temporary:
            directory = Path(temporary)
            log = directory / "test.log"
            result = execute([sys.executable, "-c", "print('evidence'); raise SystemExit(7)"],
                             directory, log, dict(os.environ), 10)
            self.assertEqual(result["returncode"], 7)
            self.assertEqual(log.read_text().strip(), "evidence")
            self.assertEqual(result["log_sha256"], digest(log))

    def test_plan_links(self):
        tools = Path(__file__).resolve().parent
        plan = json.loads((tools / "acceptance_plan.json").read_text())
        ids = [criterion["id"] for criterion in plan["criteria"]]
        self.assertEqual(len(ids), len(set(ids)))
        self.assertTrue(all(criterion["gap"] for criterion in plan["criteria"]))
        names = plan["unit_tests"] + [test["name"] for test in plan["solver_tests"]]
        for name in names:
            self.assertTrue((tools.parents[1] / "TESTS" / name / "run_test.sh").is_file())

    def test_candidate_overlay_excludes_ignored_and_tracks_removals(self):
        from unittest.mock import patch
        with tempfile.TemporaryDirectory(prefix="imex-audit-overlay-") as temporary:
            root = Path(temporary)
            repo, export = root / "repo", root / "export"
            repo.mkdir()
            export.mkdir()
            (repo / "source.f90").write_text("candidate source\n")
            (repo / "new_test.f90").write_text("new test\n")
            (repo / "ignored.o").write_bytes(b"stale object")
            (export / "removed.f90").write_text("old source\n")
            answers = [b"source.f90\0removed.f90\0", b"new_test.f90\0",
                       b"candidate patch", " M source.f90\n D removed.f90\n?? new_test.f90\n"]
            with patch("run_acceptance.subprocess.check_output", side_effect=answers):
                metadata = overlay_worktree(repo, export)
            self.assertEqual((export / "source.f90").read_text(), "candidate source\n")
            self.assertTrue((export / "new_test.f90").is_file())
            self.assertFalse((export / "removed.f90").exists())
            self.assertFalse((export / "ignored.o").exists())
            self.assertTrue(metadata["base_revision_only"])
            self.assertEqual(metadata["patch_sha256"], digest(root / "candidate.patch"))


if __name__ == "__main__":
    unittest.main()

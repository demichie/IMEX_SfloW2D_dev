"""Regression tests for MkDocs example discovery and metadata preservation."""
import hashlib
import json
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZIP_DEFLATED, ZipFile

from build_examples import generate, parse_readme


class ExampleDocumentationTests(unittest.TestCase):
    def test_mixed_readmes_and_supporting_directories(self):
        with TemporaryDirectory() as tmp:
            repo = Path(tmp)
            website = repo / "docs" / "website"
            website.mkdir(parents=True)
            (website / "index.md").write_text("# Home\n", encoding="utf-8")
            (repo / "docs" / "reference.md").write_text("# Reference\n", encoding="utf-8")
            (repo / "docs" / "development-progress.json").write_text(json.dumps({
                "sources": {"ref": "reference.md"},
                "groups": [{"name": "Core", "items": [["A01", "Example milestone", "completed", "ref"]]}],
            }), encoding="utf-8")
            # The generated website requires both repository-owned logo assets.
            for filename in ("IMEX-SfloW2D.svg", "IMEX-SfloW2D.png"):
                (repo / "docs" / filename).write_bytes(("fixture-" + filename).encode("ascii"))
            (repo / "mkdocs.yml").write_text(
                "site_name: IMEX-SfloW2D\nnav:\n# GENERATED_NAVIGATION\n",
                encoding="utf-8",
            )
            etna = repo / "EXAMPLES" / "EXAMPLE_ETNA_TWO_LAYER"
            etna.mkdir(parents=True)
            (etna / "IMEX_SfloW2D.inp").write_text("", encoding="utf-8")
            (etna / "README.md").write_text(
                "# Etna two-layer collapse\n\n"
                "A lower-layer flow and an initially dry upper current.\n\n"
                "See [the theory](../../docs/TWO_LAYER_HYPERBOLICITY.md).\n"
                "See [the source](../../docs/FORTRAN_STYLE.md).\n"
                "\n## Documentation provenance\n"
                "This is internal migration history.\n"
                "\n## Physical assumptions\n"
                "The two-layer model has density and shear limits.\n",
                encoding="utf-8",
            )
            dem = etna / "DEM"
            dem.mkdir()
            (dem / "README.md").write_text("# DEM instructions\n", encoding="utf-8")
            template = etna / "templatedir"
            template.mkdir()
            (template / "IMEX_SfloW2D.inp").write_text("", encoding="utf-8")
            (template / "README.md").write_text("# Supporting template\n", encoding="utf-8")

            bump = repo / "EXAMPLES" / "EXAMPLE_BUMP" / "SUBCRITICAL"
            bump.mkdir(parents=True)
            (bump / "IMEX_SfloW2D.template").write_text("", encoding="utf-8")
            (bump / "README.md").write_text(
                "---\ntitle: Subcritical bump\nsummary: A benchmark\n"
                "category: Analytical benchmarks\ntags: [benchmark]\n---\n"
                "# Subcritical bump\n\nBenchmark details.\n",
                encoding="utf-8",
            )
            output = repo / "build" / "docs-generated"
            self.assertEqual(generate(repo, output, "abc123", "owner/repo"), 2)
            for filename in ("IMEX-SfloW2D.svg", "IMEX-SfloW2D.png"):
                self.assertEqual(
                    (output / "docs" / "assets" / "images" / filename).read_bytes(),
                    (repo / "docs" / filename).read_bytes(),
                )
            self.assertTrue((output / "docs" / "examples" / "EXAMPLE_ETNA_TWO_LAYER" / "index.md").is_file())
            self.assertFalse((output / "docs" / "examples" / "EXAMPLE_ETNA_TWO_LAYER" / "DEM").exists())
            self.assertFalse((output / "docs" / "examples" / "EXAMPLE_ETNA_TWO_LAYER" / "templatedir").exists())
            catalogue = (output / "docs" / "examples" / "index.md").read_text(encoding="utf-8")
            self.assertIn("Etna two-layer collapse", catalogue)
            self.assertIn("Subcritical bump", catalogue)
            self.assertIn("Two-layer flows", catalogue)
            rendered = (output / "docs" / "examples" / "EXAMPLE_ETNA_TWO_LAYER" / "index.md").read_text()
            self.assertIn("[the theory](../../model/hyperbolicity.md)", rendered)
            self.assertNotIn("internal migration history", rendered)
            self.assertIn("The two-layer model has density and shear limits.", rendered)
            self.assertIn("https://github.com/owner/repo/blob/abc123/docs/FORTRAN_STYLE.md", rendered)
            nav = (output / "mkdocs.generated.yml").read_text()
            self.assertIn("getting-started/docker.md", nav)
            self.assertIn("      - Gas-particle flows:", nav)
            self.assertIn("      - Lahars:", nav)
            self.assertIn("      - Lava:", nav)
            gas_section = nav.split("      - Gas-particle flows:", 1)[1].split("      - Lahars:", 1)[0]
            lahar_section = nav.split("      - Lahars:", 1)[1].split("      - Lava:", 1)[0]
            lava_section = nav.split("      - Lava:", 1)[1].split("      - Numerical methods:", 1)[0]
            self.assertIn("model/vertical-profiles.md", gas_section)
            self.assertIn("model/two-layer.md", gas_section)
            self.assertIn("model/lahar-rheology.md", lahar_section)
            self.assertIn("model/lahar-processes.md", lahar_section)
            self.assertIn("model/thermal.md", lava_section)
            self.assertIn("model/lava-profiles.md", lava_section)
            self.assertNotIn("model/thermal.md", gas_section + lahar_section)
            self.assertIn("model/two-layer.md", nav)
            self.assertIn("model/coupling.md", nav)
            self.assertIn("model/interlayer-processes.md", nav)
            self.assertIn("getting-started/netcdf-fields.md", nav)
            self.assertIn("references/index.md", nav)
            self.assertIn("  - Development progress: development-progress.md", nav)
            progress = (output / "docs" / "development-progress.md").read_text(encoding="utf-8")
            self.assertIn("| A01 | Example milestone | Completed |", progress)
            self.assertIn("https://github.com/owner/repo/blob/abc123/docs/reference.md", progress)
            self.assertTrue((output / "docs" / "assets/images/development-progress.svg").is_file())
            self.assertNotIn("development/", nav)
            self.assertNotIn("  - Doxygen:", nav)
            self.assertNotIn("Automatically generated", catalogue)

    def test_new_examples_ship_original_input_rasters(self):
        """Check the archived raster, not compression metadata or timestamps."""
        repo = Path(__file__).resolve().parents[2]
        distribution = set(
            line.strip().removesuffix("\\").strip()
            for line in (repo / "Makefile.am").read_text(encoding="utf-8").splitlines()
        )
        cases = (
            (
                "EXAMPLES/EXAMPLE_ENSEMBLE_VULCANO/DEM/vulcano_sea0.zip",
                "vulcano_sea0.asc",
                "a6950ad11d0fd5633c6be64ea3ab7fe08d179a661c3efa7532b930d7d770a946",
            ),
            (
                "EXAMPLES/EXAMPLE_ENSEMBLE_VULCANO/SOURCE_AREA/mask_forgia_vecchia.zip",
                "mask_forgia_vecchia.asc",
                "cf366182d0cdd29f6b0f84f87a222b29fe78f7c48b998b92bbc7ab93bec20fb3",
            ),
            (
                "EXAMPLES/EXAMPLE_ENSEMBLE_VULCANO/OBSERVATIONS/vulcano_hmax_synthetic.zip",
                "vulcano_hmax_synthetic.asc",
                "7bba6c86dd7aa8090e43d1e17cf38250a98997ba708a9c57a929657a972ed34c",
            ),
            (
                "EXAMPLES/EXAMPLE_LAVA_IMO/DEM/DEM.zip",
                "DEM.asc",
                "365a4ea653f507166b1ce81edb123230bdf3ccf089ad8f88b064f7ca96d88bda",
            ),
        )
        for archive, member, expected in cases:
            with self.subTest(archive=archive):
                self.assertIn(archive, distribution)
                self.assertNotIn(str(Path(archive).with_name(member)), distribution)
                with ZipFile(repo / archive) as raster_zip:
                    self.assertIn(member, raster_zip.namelist())
                    digest = hashlib.sha256()
                    with raster_zip.open(member) as raster:
                        for chunk in iter(lambda: raster.read(1024 * 1024), b""):
                            digest.update(chunk)
                    self.assertEqual(digest.hexdigest(), expected,
                                     "Archived terrain differs from the original raster")

    def test_vulcano_raster_preparation(self):
        repo = Path(__file__).resolve().parents[2]
        source = repo / "EXAMPLES/EXAMPLE_ENSEMBLE_VULCANO/prepareRasters.sh"
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            script = root / source.name
            shutil.copyfile(source, script)
            rasters = (
                root / "DEM/vulcano_sea0.asc",
                root / "SOURCE_AREA/mask_forgia_vecchia.asc",
                root / "OBSERVATIONS/vulcano_hmax_synthetic.asc",
            )
            for target in rasters:
                target.parent.mkdir()
                with ZipFile(target.with_suffix(".zip"), "w", ZIP_DEFLATED) as archive:
                    archive.writestr(target.name, target.name + "\\n")

            subprocess.run(["bash", str(script)], check=True, capture_output=True)
            for target in rasters:
                self.assertEqual(target.read_bytes(), (target.name + "\\n").encode())
            rasters[0].write_bytes(b"existing raster")
            subprocess.run(["bash", str(script)], check=True, capture_output=True)
            self.assertEqual(rasters[0].read_bytes(), b"existing raster")

            # A failed extraction must not leave a partial input at the target.
            target = rasters[-1]
            target.unlink()
            target.with_suffix(".zip").write_bytes(b"not a zip file")
            failure = subprocess.run(["bash", str(script)], capture_output=True)
            self.assertNotEqual(failure.returncode, 0)
            self.assertFalse(target.exists())
            self.assertEqual(list(target.parent.glob(target.name + ".*")), [])

    def test_invalid_explicit_front_matter_is_rejected(self):
        with TemporaryDirectory() as tmp:
            readme = Path(tmp) / "README.md"
            readme.write_text("---\ntitle: No summary\n---\n# A\n")
            with self.assertRaisesRegex(ValueError, "missing summary"):
                parse_readme(readme)


if __name__ == "__main__":
    unittest.main()

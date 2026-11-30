"""The importer against unmodified CREST and xtb output from other projects (see tests/data/real/README.md)."""
import contextlib
from io import StringIO
from pathlib import Path
import tempfile
import unittest

from conformerlens.crest import duplicate_clusters, expand, main as crest, read_ensemble, read_xtb_dipole
from conformerlens.inputs import TO_KCAL, read_csv

REAL = Path(__file__).resolve().parent / "data" / "real"
BUTANE = REAL / "hessfit_butane"
# file order after natural sorting: conf_000, conf_001, conf_004, conf_006, conf_012
ANTI_SAME, ANTI_PERMUTED, GAUCHE_SAME = (0, 3), 2, (1, 4)


class RealCrestOutput(unittest.TestCase):
    def test_ensembles_are_read_completely(self):
        for folder, count, atoms in (("deepsolv", 2, 16), ("obelix_L18", 17, 97)):
            with self.subTest(folder):
                structures, digests = read_ensemble(REAL / folder / "crest_conformers.xyz")
                self.assertEqual(len(structures), count)
                self.assertTrue(all(len(s["atoms"]) == atoms for s in structures))
                self.assertEqual(duplicate_clusters(structures, "hartree"), ([], []))  # CREST already deduplicated

    def test_relative_energies_match_crest_energies(self):
        structures, _ = read_ensemble(REAL / "obelix_L18" / "crest_conformers.xyz")
        e = [s["energy"] for s in structures]
        ours = [(x - min(e)) * TO_KCAL["hartree"] for x in e]
        listed = [float(line.split()[1]) for line in
                  (REAL / "obelix_L18" / "crest.energies").read_text(encoding="utf-8").splitlines() if line.strip()]
        self.assertEqual(len(ours), len(listed))
        for a, b in zip(ours, listed, strict=True):
            self.assertAlmostEqual(a, b, delta=0.001)  # crest.energies prints three decimals


class RealXtbOutput(unittest.TestCase):
    def test_dipole_block_in_two_xtb_versions(self):
        self.assertEqual(read_xtb_dipole(REAL / "arc" / "NCC_xTB.out"), (1.44, "6.5.1"))
        value, version = read_xtb_dipole(BUTANE / "conf_000" / "xtb.out")
        self.assertEqual(version, "6.7.1")
        self.assertLess(value, 0.05)  # anti-butane is centrosymmetric

    def test_energy_after_energy_label(self):
        structures, _ = read_ensemble(expand([str(BUTANE / "conf_*" / "xtbopt.xyz")]))
        self.assertEqual([s["origin"] for s in structures], ["xtbopt.xyz#1"] * 5)
        self.assertEqual(structures[0]["energy_text"], "-13.665127753260")
        # the energy on the xtbopt.xyz comment line is the final TOTAL ENERGY of the same xtb run
        text = (BUTANE / "conf_000" / "xtb.out").read_text(encoding="utf-8", errors="replace")
        totals = [line.split()[3] for line in text.splitlines()
                  if "TOTAL ENERGY" in line]
        self.assertEqual(totals[-1], structures[0]["energy_text"])

    def test_repeats_and_permuted_copies_of_butane(self):
        structures, _ = read_ensemble(expand([str(BUTANE / "conf_*" / "xtbopt.xyz")]))
        duplicates, same_pattern = duplicate_clusters(structures, "hartree")
        self.assertEqual(sorted(map(sorted, duplicates)), sorted([list(ANTI_SAME), list(GAUCHE_SAME)]))
        anti = next(g for g in same_pattern if ANTI_PERMUTED in g)
        self.assertTrue(set(anti) & set(ANTI_SAME))
        gap = (structures[1]["energy"] - structures[0]["energy"]) * TO_KCAL["hartree"]
        self.assertAlmostEqual(gap, 0.60, delta=0.05)  # gauche above anti

    def test_import_with_xtb_dipoles_and_dropped_repeats(self):
        with tempfile.TemporaryDirectory() as d:
            args = [str(BUTANE / "conf_*" / "xtbopt.xyz"), "--xtb-dipoles", str(BUTANE / "conf_*" / "xtb.out"),
                    "--molecule-id", "butane", "--energy-protocol", "GFN2-xTB", "-o"]
            with contextlib.redirect_stdout(StringIO()), contextlib.redirect_stderr(StringIO()) as err:
                self.assertEqual(crest(args + [str(Path(d) / "all")]), 0)
                self.assertEqual(crest(args + [str(Path(d) / "kept"), "--drop-duplicates"]), 0)
            self.assertIn("Duplicates", err.getvalue())
            rows_all, meta, geoms, *_ = read_csv(Path(d) / "all" / "conformers.csv")
            rows_kept, *_ = read_csv(Path(d) / "kept" / "conformers.csv")
            self.assertEqual((len(rows_all), len(rows_kept)), (5, 3))
            self.assertEqual(meta["property_protocol"], "xtb 6.7.1 (method as run)")
            self.assertEqual(len(geoms), 5)
            self.assertIn("Duplicates", (Path(d) / "kept" / "sources.txt").read_text(encoding="utf-8"))

    def test_mismatched_counts_are_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            with contextlib.redirect_stdout(StringIO()), contextlib.redirect_stderr(StringIO()):
                code = crest([str(BUTANE / "conf_*" / "xtbopt.xyz"), "--xtb-dipoles",
                              str(BUTANE / "conf_000" / "xtb.out"), "--molecule-id", "b", "-o", str(Path(d) / "x")])
            self.assertEqual(code, 2)
            self.assertFalse((Path(d) / "x").exists())


if __name__ == "__main__":
    unittest.main()

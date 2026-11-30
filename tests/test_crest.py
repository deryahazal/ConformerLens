import contextlib
from io import StringIO
import json
from pathlib import Path
import tempfile
import unittest

from conformerlens.__main__ import main as lens
from conformerlens.core import evaluate
from conformerlens.crest import conformer_ids, duplicate_clusters, main as crest, read_ensemble
from conformerlens.inputs import infer_bonds, molfile, read_csv, xyzfile

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"
ENSEMBLE = EX / "crest_format" / "cnbpct_ensemble.xyz"
DIPOLES = EX / "crest_format" / "dipoles_b3lyp.csv"
WATER = "3\n{e}\nO 0.0 0.0 0.0\nH 0.96 0.0 0.0\nH -0.24 0.93 0.0\n"


def quiet(fn, *args):
    with contextlib.redirect_stdout(StringIO()), contextlib.redirect_stderr(StringIO()):
        return fn(list(map(str, args)))


class CrestImportTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def write(self, name, text):
        path = self.root / name
        path.write_text(text, encoding="utf-8")
        return path

    def convert(self, ensemble, props, out="lens", *extra):
        return quiet(crest, ensemble, "--properties", props, "--molecule-id", "m", "--property-protocol", "p",
                     "-o", self.root / out, *extra)

    def test_reads_crest_layout(self):
        structures, digests = read_ensemble(ENSEMBLE)
        self.assertEqual(len(structures), 10)
        self.assertEqual([len(d) for d in digests.values()], [64])
        self.assertTrue(all(len(s["atoms"]) == 48 for s in structures))
        self.assertEqual(structures[0]["energy_text"], "-4128.726720248880")
        self.assertEqual([s["energy"] for s in structures], sorted(s["energy"] for s in structures))

    def test_end_to_end_matches_the_csv_route(self):
        self.assertEqual(quiet(crest, ENSEMBLE, "--properties", DIPOLES, "--molecule-id", "omegacsd_CNBPCT",
                               "--energy-protocol", "DLPNO-CCSD(T)_cc-pVTZ", "--property-protocol", "B3LYP",
                               "-o", self.root / "lens"), 0)
        rows, meta, geoms, *_ = read_csv(self.root / "lens" / "conformers.csv")
        ref_rows, ref_meta, *_ = read_csv(EX / "cnbpct_dlpno.csv")
        got, ref = evaluate(rows, 298.15), evaluate(ref_rows, 298.15)
        self.assertAlmostEqual(got["mean"], ref["mean"], places=9)
        self.assertAlmostEqual(got["single_conformer_deviation"], ref["single_conformer_deviation"], places=9)
        self.assertEqual(got["minimum_ids"], ["conf001"])
        self.assertTrue(all(len(g["bonds"]) == 50 and g["bonds_inferred"] for g in geoms.values()))
        self.assertEqual(quiet(lens, self.root / "lens" / "conformers.csv", "--electronic", "-o", self.root / "r"), 0)
        record = json.loads((self.root / "r" / "scenario.json").read_text(encoding="utf-8"))
        self.assertEqual(len(record["geometry_sha256"]), 10)

    def test_inferred_bonds_match_mol_tables(self):
        for path in sorted((EX / "geometries").glob("*.mol")):
            mol = molfile(path)
            self.assertEqual({tuple(sorted(b[:2])) for b in infer_bonds(mol["atoms"])},
                             {tuple(sorted(b[:2])) for b in mol["bonds"]}, path.name)

    def test_property_table_by_position_or_id(self):
        ens = self.write("e.xyz", WATER.format(e="-5.07") + WATER.format(e="-5.06"))
        for table in ("conformer,value\n1,1.85\n2,2.10\n", "conformer,value\nconf002,2.10\nconf001,1.85\n"):
            with self.subTest(table=table):
                out = f"o{len(list(self.root.iterdir()))}"
                self.assertEqual(self.convert(ens, self.write("p.csv", table), out), 0)
                rows, *_ = read_csv(self.root / out / "conformers.csv")
                self.assertEqual([(r.key, r.value) for r in rows], [("conf001", 1.85), ("conf002", 2.10)])

    def test_rejections_leave_no_output(self):
        good = WATER.format(e="-5.07") + WATER.format(e="-5.06")
        props = "conformer,value\n1,1.0\n2,2.0\n"
        cases = {
            "no energy": (WATER.format(e="water") + WATER.format(e="-5.0"), props, ()),
            "atom count": ("4\n-5.0\nO 0 0 0\nH 1 0 0\nH 0 1 0\n", "conformer,value\n1,1\n", ()),
            "other molecule": (WATER.format(e="-5.07") + "2\n-1.1\nH 0 0 0\nH 0.74 0 0\n", props, ()),
            "missing value": (good, "conformer,value\n1,1.0\n", ()),
            "unknown conformer": (good, props + "3,3.0\n", ()),
            "duplicate": (good, "conformer,value\n1,1.0\n1,2.0\n2,2.0\n", ()),
            "not finite": (good, "conformer,value\n1,nan\n2,2.0\n", ()),
            "columns": (good, "id,dipole\n1,1.0\n2,2.0\n", ()),
            "gibbs without standard state": (good, props, ("--energy-kind", "gibbs")),
            "dipole of an ion": (good, props, ("--charge", "1")),
        }
        for name, (ens, table, extra) in cases.items():
            with self.subTest(name):
                out = self.root / f"bad_{name.replace(' ', '_')}"
                self.assertEqual(self.convert(self.write("bad.xyz", ens), self.write("bad.csv", table), out.name,
                                              *extra), 2)
                self.assertFalse(out.exists())

    def test_existing_output_is_kept(self):
        ens = self.write("e.xyz", WATER.format(e="-5.07"))
        props = self.write("p.csv", "conformer,value\n1,1.85\n")
        (self.root / "taken").mkdir()
        self.assertEqual(self.convert(ens, props, "taken"), 2)
        self.assertEqual(list((self.root / "taken").iterdir()), [])

    def test_ids_widen_for_large_ensembles(self):
        self.assertEqual(conformer_ids(3), ["conf001", "conf002", "conf003"])
        self.assertEqual(conformer_ids(1200)[-1], "conf1200")

    def test_bad_options_are_named_before_files_are_read(self):
        for extra, word in ((["--charge", "1"], "--charge"), (["--temperature", "0"], "--temperature"),
                            (["--multiplicity", "0"], "--multiplicity")):
            with self.subTest(extra=extra):
                err = StringIO()
                with contextlib.redirect_stdout(StringIO()), contextlib.redirect_stderr(err):
                    code = crest(["missing.xyz", "--properties", "missing.csv", "--molecule-id", "m",
                                  "--property-protocol", "p", "-o", str(self.root / "x"), *extra])
                self.assertEqual(code, 2)
                self.assertIn(word, err.getvalue())  # named before the missing files are noticed

    def test_duplicates_match_the_kept_structure_directly(self):
        # 0 -> 0.077 -> 0.154 angstrom: each step is within 0.125 A, but the ends are not
        def struct(dz):
            return {"atoms": [["O", 0, 0, 0], ["H", 0.96 + dz, 0, 0], ["C", 0, 1.4, 0.5],
                              ["N", 1.2, 1.0, -0.8], ["H", -0.5, -0.6, 0.9]], "energy": -10.0}
        duplicates, _ = duplicate_clusters([struct(0.0), struct(0.077), struct(0.154)], "hartree")
        self.assertEqual(duplicates, [[0, 1]])

    def test_single_structure_xyz_geometry(self):
        path = self.write("w.xyz", WATER.format(e="water"))
        geo = xyzfile(path)
        self.assertEqual(len(geo["atoms"]), 3)
        self.assertEqual(sorted(tuple(b[:2]) for b in geo["bonds"]), [(0, 1), (0, 2)])
        with self.assertRaises(ValueError):
            xyzfile(self.write("two.xyz", WATER.format(e="1") + WATER.format(e="2")))


if __name__ == "__main__":
    unittest.main()

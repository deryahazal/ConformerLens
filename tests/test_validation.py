"""The pre-registered validation code, run end to end on synthetic pipeline output."""
import csv
import itertools
import json
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
VAL = ROOT / "validation"
sys.path.insert(0, str(VAL))
sys.path.insert(0, str(VAL / "pipeline"))
import analyze  # noqa: E402
import collect  # noqa: E402
import stages  # noqa: E402

try:
    import rdkit  # noqa: F401
    HAVE_RDKIT = True
except ImportError:
    HAVE_RDKIT = False

KCAL = 1 / 627.5094740631  # hartree per kcal/mol


def xyz_block(energy, shift):
    return (f"3\n {energy:.10f}\nO 0.0 0.0 {shift:.3f}\nH 0.96 0.0 {shift:.3f}\n"
            f"H -0.24 0.93 {shift:.3f}\n")


def orca_out(energy, dipole):
    return (f"FINAL SINGLE POINT ENERGY      {energy:.12f}\n"
            f"Magnitude (Debye)      :      {dipole:.5f}\n****ORCA TERMINATED NORMALLY****\n")


def xtb_out(dipole):
    return ("   * xtb version 6.7.1 (synthetic)\nmolecular dipole:\n"
            "                 x           y           z       tot (Debye)\n q only:  0.000  0.000  0.000\n"
            f"   full:        0.000       0.000       0.000       {dipole:.3f}\n")


def make_molecule(work, name, gaps_kcal, dipoles, ref_missing=False):
    """One finished molecule: same energies at every level, given dipoles at every level."""
    d = work / name
    d.mkdir(parents=True)
    (d / "molecule.json").write_text(json.dumps({"molecule_id": name, "charge": 0, "multiplicity": 1}))
    energies = [-10.0 + g * KCAL for g in gaps_kcal]
    (d / "crest_conformers.xyz").write_text("".join(xyz_block(e, 0.01 * i) for i, e in enumerate(energies)))
    stages.split(d)
    confs = [c["conformer"] for c in stages.conformers(d)]
    by_id = dict(zip(confs, sorted(zip(energies, dipoles, strict=True)), strict=True))
    for c, (e, mu) in by_id.items():
        (d / c / "xtb.out").write_text(xtb_out(mu))
        (d / c / "cheap_dipole.out").write_text(orca_out(e, mu))
    stages.orca_inputs(d, "reference", 1, 100)
    for c in json.loads((d / "reference_selected.json").read_text()):
        if not ref_missing:
            (d / c / "reference.out").write_text(orca_out(*by_id[c]))


def build(work, risky, safe, failed=0):
    rows = []
    for i in range(risky):   # near-degenerate conformers with very different dipoles
        make_molecule(work, f"R{i:02d}", [0.0, 0.3, 2.0], [1.0, 5.0, 3.0])
        rows.append(f"R{i:02d}")
    for i in range(safe):    # every dipole within 0.2 D: the mean cannot move by 0.5 D
        make_molecule(work, f"S{i:02d}", [0.0, 0.5, 1.0], [2.0, 2.1, 2.2])
        rows.append(f"S{i:02d}")
    for i in range(failed):
        make_molecule(work, f"F{i:02d}", [0.0, 0.3], [1.0, 5.0], ref_missing=True)
        rows.append(f"F{i:02d}")
    sel = work / "selection.csv"
    with sel.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["order", "molecule_id", "smiles"])
        w.writerows([n, name, "O"] for n, name in enumerate(rows, 1))
    return sel


class PipelineAndAnalysis(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.work = Path(self.tmp.name)

    def run_analysis(self, *extra):
        sel = self.work / "selection.csv"
        collect.main(self.work, sel, self.work / "collected.json")
        out = self.work / "results"
        subprocess.run([sys.executable, "-I", str(VAL / "analyze.py"), str(self.work / "collected.json"), str(out),
                        *extra], check=True, capture_output=True)
        return json.loads((out / "results.json").read_text(encoding="utf-8")), (out / "summary.md").read_text("utf-8")

    def test_reference_window_follows_the_protocol(self):
        rule = stages.STAGES["reference"]
        self.assertEqual((rule["select_by"], rule["window_kcal"], rule["max_conformers"]), ("cheap_dipole", 3.5, 25))
        make_molecule(self.work, "W", [0.0, 3.4, 3.6, 10.0], [1, 2, 3, 4])
        self.assertEqual(json.loads((self.work / "W" / "reference_selected.json").read_text()),
                         ["conf_001", "conf_002"])  # 3.5 kcal/mol window of B97-3c energies, lowest first
        inp = (self.work / "W" / "conf_001" / "reference.inp").read_text()
        self.assertTrue(inp.startswith(stages.STAGES["reference"]["orca_keywords"]))
        self.assertIn("* xyzfile 0 1 conf.xyz", inp)

    def test_reference_is_capped_at_the_lowest_conformers(self):
        gaps = [0.1 * i for i in range(30)]   # all 30 inside the window
        make_molecule(self.work, "C", gaps, [1.0] * 30)
        chosen = json.loads((self.work / "C" / "reference_selected.json").read_text())
        self.assertEqual(chosen, [f"conf_{n:03d}" for n in range(1, 26)])

    def test_supported_verdicts(self):
        build(self.work, risky=16, safe=30, failed=2)
        res, text = self.run_analysis()
        a = res["analysis"]
        self.assertEqual((a["n_complete"], a["positives"], len(res["failures"])), (46, 16, 2))
        self.assertEqual(set(res["failures"].values()), {"failed: reference"})
        self.assertEqual(a["H1"]["verdict"], "supported")
        self.assertAlmostEqual(a["H1"]["auc"], 1.0)
        self.assertEqual((a["H2"]["out_of_reach"], a["H2"]["at_risk_among_them"]), (30, 0))
        self.assertAlmostEqual(a["H2"]["upper_95"], 1 - 0.05 ** (1 / 30), places=6)  # 0.0950
        self.assertEqual(a["H2"]["verdict"], "supported")
        self.assertIn("| H1 discrimination | AUC 1.000", text)

    def test_underpowered_and_unsupported(self):
        build(self.work, risky=5, safe=20)
        a = self.run_analysis()[0]["analysis"]
        self.assertEqual(a["H1"]["verdict"], "inconclusive (underpowered)")
        self.assertEqual(a["H3"]["verdict"], "inconclusive (underpowered)")
        # 0 of 20 out of reach at risk: the upper bound (0.139) cannot pass, so the verdict is inconclusive
        self.assertEqual(a["H2"]["verdict"], "inconclusive (fewer than 29 molecules out of reach)")
        self.assertAlmostEqual(a["H2"]["upper_95"], 1 - 0.05 ** (1 / 20), places=6)

    def test_descriptive_mode(self):
        build(self.work, risky=2, safe=2)
        res, text = self.run_analysis("--descriptive")
        self.assertEqual(res["analysis"]["at_risk_crest_ensemble"], 2)
        self.assertIn("descriptive, E4", text)


class StatisticsHelpers(unittest.TestCase):
    def test_auc_matches_pair_counting(self):
        rng = random.Random(4)
        for _ in range(50):
            n = rng.randint(4, 15)
            y = [rng.random() < 0.4 for _ in range(n)]
            s = [rng.choice([0.0, 0.5, 1.0, rng.random()]) for _ in range(n)]
            pos = [v for v, t in zip(s, y, strict=True) if t]
            neg = [v for v, t in zip(s, y, strict=True) if not t]
            if not pos or not neg:
                self.assertIsNone(analyze.auc(y, s))
                continue
            brute = sum((a > b) + 0.5 * (a == b) for a, b in itertools.product(pos, neg)) / (len(pos) * len(neg))
            self.assertAlmostEqual(analyze.auc(y, s), brute, places=12)

    def test_clopper_pearson(self):
        self.assertAlmostEqual(analyze.clopper_pearson_upper(0, 30), 1 - 0.05 ** (1 / 30), places=8)
        up = analyze.clopper_pearson_upper(3, 60)
        tail = sum(math.comb(60, i) * up ** i * (1 - up) ** (60 - i) for i in range(4))
        self.assertAlmostEqual(tail, 0.05, places=6)
        self.assertEqual(analyze.clopper_pearson_upper(5, 5), 1.0)
        self.assertIsNone(analyze.clopper_pearson_upper(0, 0))

    def test_recall_counts_ties_at_the_cut_proportionally(self):
        # 10 molecules, top 3 flagged: one clear positive, then four tied scores holding one positive
        y = [True, False, True, False, False, False, False, False, False, True]
        s = [9.0, 5.0, 5.0, 5.0, 5.0, 1.0, 1.0, 1.0, 1.0, 0.0]
        self.assertAlmostEqual(analyze.recall_at(y, s, 0.3), (1 + 1 * 2 / 4) / 3, places=12)
        self.assertAlmostEqual(analyze.recall_at(y, list(reversed(range(10))), 0.3), 2 / 3, places=12)
        self.assertIsNone(analyze.recall_at([False] * 4, [1, 2, 3, 4], 0.5))

    def test_out_of_reach_ranks_least_fragile(self):
        self.assertEqual(analyze.fragility([0.2, math.inf, 1.0]), [-0.2, -1e12, -1.0])


class FreezeAndSelection(unittest.TestCase):
    def test_every_frozen_file_exists_and_hashes_ignore_line_endings(self):
        sys.path.insert(0, str(VAL))
        import freeze
        self.assertEqual([f for f in freeze.FILES if not (ROOT / f).exists()], [])
        with tempfile.TemporaryDirectory() as d:
            lf, crlf = Path(d) / "lf.txt", Path(d) / "crlf.txt"
            lf.write_bytes(b"a\nb\n")
            crlf.write_bytes(b"a\r\nb\r\n")
            old = freeze.ROOT
            try:
                freeze.ROOT = Path(d)
                self.assertEqual(freeze.digest("lf.txt"), freeze.digest("crlf.txt"))
            finally:
                freeze.ROOT = old

    @unittest.skipUnless(HAVE_RDKIT, "RDKit not installed")
    def test_filters_and_embedding(self):
        sys.path.insert(0, str(VAL))
        import prepare
        import select_molecules as sm
        from rdkit import Chem
        f = sm.PROTOCOL["selection"]["arm_B"]["filters"]
        good = "CCOC(=O)CCCC(=O)NCCOC"  # neutral, flexible, three N/O
        self.assertTrue(sm.passes(Chem.MolFromSmiles(good), f))
        for bad in ("CCCCCCCCCCCC", "CC(=O)[O-]", "C[N+](C)(C)CCOC(=O)CCCC", "c1ccccc1", "CCOC(=O)CC.O"):
            self.assertFalse(sm.passes(Chem.MolFromSmiles(bad), f), bad)
        self.assertTrue(sm.passes(Chem.MolFromSmiles("CCOC(=O)CCc1ccc([N+](=O)[O-])cc1CO"), f))  # nitro allowed
        xyz, charge = prepare.start_structure(good, 2033)
        self.assertEqual((int(xyz.split()[0]), charge), (Chem.AddHs(Chem.MolFromSmiles(good)).GetNumAtoms(), 0))
        self.assertEqual(xyz, prepare.start_structure(good, 2033)[0])  # seeded, reproducible


if __name__ == "__main__":
    unittest.main()

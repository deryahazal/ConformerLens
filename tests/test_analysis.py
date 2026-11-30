import contextlib
import csv
from io import StringIO
import json
import math
from pathlib import Path
import tempfile
import unittest

from conformerlens.__main__ import main
from conformerlens.core import Conformer, R, evaluate, leave_one_out, sample_gap, screen
from conformerlens.inputs import read_csv, read_groups

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"
T = 298.15
PAIR = [Conformer("A", 0, 1.5), Conformer("B", .3, 4.5)]


class NumericalTests(unittest.TestCase):
    def test_closed_form_and_flip(self):
        for off in (0, -.3, -.4):
            got = evaluate(PAIR, T, "B", off)
            b = 1 / (1 + math.exp((.3 + off) / (R*T)))
            self.assertAlmostEqual(got["weights"][1], b, places=12)
            self.assertAlmostEqual(got["mean"], 1.5 + 3*b, places=12)
            self.assertAlmostEqual(got["rms"], math.sqrt((1-b)*1.5**2 + b*4.5**2), places=12)
        self.assertEqual(evaluate(PAIR, T, "B", -.4)["minimum_ids"], ["B"])
        self.assertEqual(evaluate(PAIR, T, "B", -.3)["dominant_ids"], ["A", "B"])

    def test_single_conformer_deviation(self):
        base = evaluate(PAIR, T)
        self.assertAlmostEqual(base["single_conformer_deviation"], base["mean"] - 1.5, places=12)
        tie = evaluate([Conformer("A", 0, 1), Conformer("B", 0, 5)], T)
        self.assertAlmostEqual(tie["single_conformer_deviation"], 2)  # worst case over tied minima

    def test_origin_and_order(self):
        moved = [Conformer("B", 300.3, 4.5), Conformer("A", 300., 1.5)]
        self.assertAlmostEqual(evaluate(PAIR,T)["mean"], evaluate(moved,T)["mean"], places=11)

    def test_degeneracy_and_ties(self):
        result = evaluate([Conformer("A",0,0), Conformer("B",0,3,2)], T)
        self.assertAlmostEqual(result["mean"], 2)
        self.assertEqual(result["minimum_ids"], ["A","B"])
        self.assertEqual(result["dominant_ids"], ["B"])

    def test_uniform_property_and_extreme_gap(self):
        for shift in (-10000, 0, 10000):
            self.assertAlmostEqual(evaluate([Conformer("A",0,3),Conformer("B",.1,3)],T,"B",shift)["mean"],3)

    def test_negative_property_values(self):
        got = evaluate([Conformer("A", 0, -2.0), Conformer("B", 0, 4.0)], T)
        self.assertAlmostEqual(got["mean"], 1.0)

    def test_local_slope(self):
        step=1e-5
        slope=(evaluate(PAIR,T,"B",step)["mean"]-evaluate(PAIR,T,"B",-step)["mean"])/(2*step)
        self.assertAlmostEqual(evaluate(PAIR,T)["derivative_per_kcal"][1],slope, places=8)

    def test_screen_summary(self):
        s = screen(PAIR, T)
        self.assertEqual((s["conformers"], s["minimum_ids"], s["most_sensitive_id"]), (2, ["A"], "A"))
        self.assertAlmostEqual(s["value_range"], 3)
        self.assertAlmostEqual(s["single_conformer_deviation"], evaluate(PAIR, T)["mean"] - 1.5)
        self.assertAlmostEqual(s["max_abs_derivative_per_kcal"],
                               max(map(abs, evaluate(PAIR, T)["derivative_per_kcal"])))
        tie = screen([Conformer("A", 0, 1.0), Conformer("B", 0, 4.0), Conformer("C", 0.2, 2.0)], T)
        self.assertAlmostEqual(abs(tie["minimum_value"] - tie["mean"]), tie["single_conformer_deviation"])

    def test_leave_one_out_underflow(self):
        table=[Conformer("dominant",0,1),Conformer("rare",10000,9)]
        self.assertEqual(leave_one_out(table,T),[9.,1.])
        self.assertEqual(leave_one_out(table[:1],T),[None])

    def test_uncertainty_analytic_and_reproducible(self):
        first=sample_gap(PAIR,T,"B",0,.3,100000,2026)
        self.assertEqual(first,sample_gap(PAIR,T,"B",0,.3,100000,2026))
        self.assertAlmostEqual(first["prob_target_strictly_lowest"],.158655,delta=.005)
        self.assertAlmostEqual(first["q05"],2.122925,delta=.02)
        self.assertAlmostEqual(first["q95"],3.242735,delta=.02)


class CliBase(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)

    def write(self, rows, name="trial.csv"):
        path=self.root/name
        with path.open("w",newline="",encoding="utf-8") as f:
            writer=csv.DictWriter(f,rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
        return path

    def example_rows(self):
        with (EX/"two_state.csv").open(encoding="utf-8") as f:
            return list(csv.DictReader(f))

    def changed_input(self, **changes):
        rows=self.example_rows()
        rows[-1].update(changes)
        return self.write(rows)

    def cli(self, *args):
        with contextlib.redirect_stdout(StringIO()),contextlib.redirect_stderr(StringIO()):
            return main(list(map(str,args)))


class DataAndCliTests(CliBase):
    def test_unit_conversion(self):
        table,meta,*_=read_csv(self.changed_input(energy_unit="kJ/mol",energy=str(.3*4.184)))
        self.assertAlmostEqual(evaluate(table,meta["temperature_K"])["mean"],2.6281543276,places=8)

    def test_invalid_and_mixed_inputs(self):
        for change in (dict(energy="nan"),dict(energy_kind="electronic"),dict(property_value="-1"),
                       dict(charge="1"),dict(temperature_K="300"),dict(energy_unit="eV"),
                       dict(conformer_id="A"),dict(energy_protocol="other"),dict(property_protocol="other"),
                       dict(property_unit="debye"),dict(degeneracy="2"),dict(geometry_file="../outside.mol"),
                       dict(charge="one"),dict(multiplicity="0")):
            with self.subTest(change=change),self.assertRaises(ValueError):
                read_csv(self.changed_input(**change))

    def test_legacy_dipole_columns(self):
        rows=[]
        for r in self.example_rows():
            r["dipole_D"],r["dipole_protocol"]=r.pop("property_value"),r.pop("property_protocol")
            del r["property_name"],r["property_unit"]
            rows.append(r)
        table,meta,*_=read_csv(self.write(rows))
        self.assertEqual((meta["property_name"],meta["property_unit"]),("dipole magnitude","D"))
        self.assertAlmostEqual(evaluate(table,meta["temperature_K"])["mean"],2.6281543276,places=8)
        rows[0]["property_value"]="1"
        with self.assertRaises(ValueError):
            read_csv(self.write(rows,"both.csv"))

    def test_general_property_allows_charges_and_signs(self):
        rows=self.example_rows()
        for r,v in zip(rows,("-3.2","170.4"), strict=True):
            r.update(charge="1",property_name="13C shift C7",property_unit="ppm",
                     property_protocol="GIAO",property_value=v)
        path=self.write(rows)
        table,meta,*_=read_csv(path)
        self.assertEqual(meta["charge"],1)
        self.assertEqual(self.cli(path,"-o",self.root/"nmr"),0)
        record=json.loads((self.root/"nmr"/"scenario.json").read_text(encoding="utf-8"))
        self.assertEqual(record["property"],{"name":"13C shift C7","unit":"ppm","protocol":"GIAO","is_dipole":False})

    def test_external_examples(self):
        for method,mean,minimum in (("b3lyp",7.935496,"rmsd91"),("dlpno",4.364983,"rmsd29")):
            path=EX/f"cnbpct_{method}.csv"
            rows,meta,geoms,*_=read_csv(path)
            self.assertEqual(len(geoms),10)
            self.assertTrue(all(len(g["atoms"])==48 and len(g["bonds"])==50 for g in geoms.values()))
            run=evaluate(rows,meta["temperature_K"])
            self.assertAlmostEqual(run["mean"],mean,places=5)
            self.assertEqual(run["minimum_ids"],[minimum])
            self.assertEqual(self.cli(path,"--electronic","-o",self.root/method),0)
            self.assertEqual(self.cli(path,"-o",self.root/"missing_opt_in"),2)
            self.assertFalse((self.root/"missing_opt_in").exists())

    def test_cli_outputs_and_no_overwrite(self):
        out=self.root/"new output"
        args=[EX/"two_state.csv","--target","B","--shift","-.4","--sigma",".3","-o",out]
        self.assertEqual(self.cli(*args),0)
        self.assertEqual({p.name for p in out.iterdir()},{"report.html","scenario.json","conformer_weights.csv"})
        record=json.loads((out/"scenario.json").read_text(encoding="utf-8"))
        self.assertAlmostEqual(record["scenario"]["mean"],3.12628585,places=7)
        self.assertIn("q95",record["uncertainty"])
        self.assertTrue(record["property"]["is_dipole"])
        self.assertEqual(self.cli(*args),2)
        self.assertEqual(self.cli(EX/"two_state.csv","--target","missing","-o",self.root/"bad"),2)
        self.assertFalse((self.root/"bad").exists())

    def test_default_target_is_most_sensitive(self):
        rows,meta,*_=read_csv(EX/"cnbpct_dlpno.csv")
        slopes=[abs(d) for d in evaluate(rows,meta["temperature_K"])["derivative_per_kcal"]]
        expected=rows[slopes.index(max(slopes))].key
        self.assertNotEqual(expected,rows[-1].key)  # the old default (last row) would differ
        self.assertEqual(self.cli(EX/"cnbpct_dlpno.csv","--electronic","-o",self.root/"default"),0)
        record=json.loads((self.root/"default"/"scenario.json").read_text(encoding="utf-8"))
        self.assertEqual(record["target"],expected)

    def test_literal_text_in_report(self):
        sample=self.changed_input(conformer_id="</script><literal>")
        self.assertEqual(self.cli(sample,"-o",self.root/"escaped"),0)
        page=(self.root/"escaped"/"report.html").read_text(encoding="utf-8")
        self.assertNotIn("</script><literal>",page)
        self.assertIn(r"</script>",page)


class ScreenTests(CliBase):
    def test_multiple_groups_need_screen(self):
        self.assertEqual(self.cli(EX/"screen_demo.csv","--electronic","-o",self.root/"single"),2)
        self.assertFalse((self.root/"single").exists())
        groups,_=read_groups(EX/"screen_demo.csv")
        self.assertEqual(len(groups),11)

    def test_screen_outputs_and_ranking(self):
        out=self.root/"screen"
        self.assertEqual(self.cli(EX/"screen_demo.csv","--electronic","--screen","--tolerance","0.5","-o",out),0)
        self.assertEqual({p.name for p in out.iterdir()},{"screen.csv","screen.json","screen.html"})
        record=json.loads((out/"screen.json").read_text(encoding="utf-8"))
        devs=[g["single_conformer_deviation"] for g in record["groups"]]
        self.assertEqual(devs,sorted(devs,reverse=True))
        self.assertEqual(sum(g["flagged"] for g in record["groups"]),sum(d>.5 for d in devs))
        cnbpct=next(g for g in record["groups"] if g["molecule_id"]=="omegacsd_CNBPCT")
        self.assertEqual((cnbpct["conformers"],cnbpct["minimum_ids"]),(10,["rmsd91"]))
        with (out/"screen.csv").open(encoding="utf-8") as f:
            self.assertEqual(len(list(csv.DictReader(f))),11)

    def test_screen_matches_single_group_run(self):
        rows=self.example_rows()
        second=[dict(r,molecule_id="copy") for r in rows]
        path=self.write(rows+second)
        out=self.root/"two"
        self.assertEqual(self.cli(path,"--screen","-o",out),0)
        record=json.loads((out/"screen.json").read_text(encoding="utf-8"))
        self.assertEqual(len(record["groups"]),2)
        self.assertIsNone(record["groups"][0]["flagged"])
        self.assertAlmostEqual(record["groups"][0]["mean"],2.6281543276,places=8)

    def test_screen_rejections(self):
        rows=self.example_rows()
        other=[dict(r,molecule_id="other",property_name="13C shift",property_unit="ppm") for r in rows]
        mixed=self.write(rows+other,"mixed.csv")
        for args in ([mixed,"--screen"],[EX/"two_state.csv","--screen","--shift","1"],
                     [EX/"two_state.csv","--screen","--energy-sd","0.3"],
                     [EX/"two_state.csv","--screen","--tolerance","-1"],
                     [EX/"screen_demo.csv","--screen"],
                     [EX/"screen_demo.csv","--electronic","--screen","--rank-by","critical"],
                     [EX/"two_state.csv","--rank-by","critical","--tolerance","0.5"]):
            with self.subTest(args=args):
                self.assertEqual(self.cli(*args,"-o",self.root/"rejected"),2)
                self.assertFalse((self.root/"rejected").exists())

    def test_rank_by_critical_energy_error(self):
        out=self.root/"critical"
        self.assertEqual(self.cli(EX/"screen_demo.csv","--electronic","--screen","--tolerance","0.5",
                                  "--rank-by","critical","-o",out),0)
        record=json.loads((out/"screen.json").read_text(encoding="utf-8"))
        crit=[g["critical_energy_error_kcal"] for g in record["groups"]]
        finite=[c for c in crit if c is not None]
        self.assertEqual(finite,sorted(finite))
        self.assertEqual(crit[len(finite):],[None]*(len(crit)-len(finite)))  # out of reach comes last
        self.assertEqual(record["rank_by"],"critical")
        ids=[g["molecule_id"] for g in record["groups"]]
        self.assertLess(ids.index("omegapdb_1is0"),7)  # missed by the deviation ranking, caught here
        self.assertIn("ranked by their critical energy error",(out/"screen.html").read_text(encoding="utf-8"))

    def test_screen_html_escapes_text(self):
        rows=[dict(r,molecule_id="<b>x</b>") for r in self.example_rows()]
        out=self.root/"esc"
        self.assertEqual(self.cli(self.write(rows),"--screen","-o",out),0)
        page=(out/"screen.html").read_text(encoding="utf-8")
        self.assertNotIn("<b>x</b>",page)
        self.assertIn("&lt;b&gt;x&lt;/b&gt;",page)

    def test_pages_use_plain_punctuation(self):
        # house style: no em or en dashes and no middle dots in the generated pages
        out=self.root/"style"
        self.assertEqual(self.cli(EX/"screen_demo.csv","--electronic","--screen","--tolerance","0.5","-o",out),0)
        pages=[(out/"screen.html").read_text(encoding="utf-8"),
               (ROOT/"conformerlens"/"report.html").read_text(encoding="utf-8"),
               (ROOT/"START_HERE.html").read_text(encoding="utf-8")]
        for page in pages:
            for ch in ("—","–","·"):
                self.assertNotIn(ch,page)
        self.assertIn("<th>Above 0.5 D</th>",pages[0])


if __name__=="__main__":
    unittest.main()

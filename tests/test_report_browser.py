"""Drive the HTML reports in a headless Chromium-family browser.

Skipped when no browser is found. Set CONFORMERLENS_BROWSER to a browser executable to choose one.
"""
import contextlib
from io import StringIO
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

from conformerlens.__main__ import main

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"


def find_browser():
    candidates = [os.environ.get("CONFORMERLENS_BROWSER")]
    candidates += [shutil.which(n) for n in ("google-chrome", "google-chrome-stable", "chromium",
                                              "chromium-browser", "msedge", "chrome")]
    candidates += [r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
                   r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
                   r"C:\Program Files\Google\Chrome\Application\chrome.exe",
                   "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"]
    return next((c for c in candidates if c and Path(c).exists()), None)


BROWSER = find_browser()


def run_probe(page, checks):
    """Append `checks` (JavaScript that throws on failure) to the page and return the probe verdict."""
    probe = ("<script>try{const by=id=>document.getElementById(id);" + checks +
             ';document.body.dataset.probe="pass"}catch(e){document.body.dataset.probe=String(e)}</script>')
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as d:
        f = Path(d) / "probe.html"
        f.write_text(page.replace("</body>", probe + "</body>"), encoding="utf-8")
        args = [BROWSER, "--headless", "--disable-gpu", "--no-first-run", "--disable-extensions",
                "--disable-background-networking", f"--user-data-dir={Path(d) / 'profile'}", "--dump-dom", f.as_uri()]
        if sys.platform.startswith("linux"):
            args.insert(1, "--no-sandbox")  # unprivileged user namespaces are blocked on recent Ubuntu runners
        out = subprocess.run(args, capture_output=True, timeout=90).stdout
    match = re.search(rb'<body[^>]*data-probe="([^"]*)"', out)
    return match[1].decode() if match else "no probe result (browser did not start?)"


@unittest.skipUnless(BROWSER, "no Chromium-family browser found")
class ReportInBrowserTests(unittest.TestCase):
    def test_start_here_controls(self):
        page = (ROOT / "START_HERE.html").read_text(encoding="utf-8")
        self.assertNotIn('src="http', page)
        self.assertNotIn("__DATA__", page)
        checks = """
         const eq=(id,v)=>{if(by(id).textContent!==v)throw Error(id+": "+by(id).textContent)};
         eq("mean","6.744 D");eq("meanLabel","Boltzmann mean dipole magnitude");
         by("zero").click();eq("mean","4.365 D");eq("minimum","rmsd29");
         if(!by("versus").textContent.includes("√⟨μ²⟩ = 5.730 D"))throw Error("rms");
         eq("captionA","rmsd29 (minimum energy)");eq("captionB","rmsd91 (target)");
         by("loaded").click();eq("minimum","rmsd91");eq("captionA","rmsd29 (lowest-energy other)");
         if(by("results").rows.length!==10)throw Error("table");
         const g=by("geomA");if(!g.getContext("2d").getImageData(0,0,g.width,g.height).data.some(x=>x>0))throw Error("empty canvas");
         by("target").value="rmsd45";by("target").dispatchEvent(new Event("change"));
         by("shift").value="-2";by("shift").dispatchEvent(new Event("input"));eq("minimum","rmsd45");
        """
        self.assertEqual(run_probe(page, checks), "pass")

    def test_generated_report_for_a_general_property(self):
        with tempfile.TemporaryDirectory() as d:
            src = (EX / "two_state.csv").read_text(encoding="utf-8")
            src = src.replace("dipole magnitude,1.5,D", "13C shift,-1.5,ppm").replace("dipole magnitude,4.5,D",
                                                                                       "13C shift,4.5,ppm")
            csv_path = Path(d) / "nmr.csv"
            csv_path.write_text(src, encoding="utf-8")
            with contextlib.redirect_stdout(StringIO()), contextlib.redirect_stderr(StringIO()):
                self.assertEqual(main([str(csv_path), "-o", str(Path(d) / "out")]), 0)
            page = (Path(d) / "out" / "report.html").read_text(encoding="utf-8")
        checks = """
         if(by("meanLabel").textContent!=="Boltzmann mean 13C shift")throw Error("label");
         if(by("propHead").textContent!=="13C shift (ppm)")throw Error("head");
         if(!by("mean").textContent.endsWith(" ppm"))throw Error("unit");
         if(by("versus").textContent.includes("√"))throw Error("rms shown for a non-dipole property");
         if(!by("geometry").hidden)throw Error("geometry section without geometries");
        """
        self.assertEqual(run_probe(page, checks), "pass")


    def test_robustness_section(self):
        with tempfile.TemporaryDirectory() as d:
            with contextlib.redirect_stdout(StringIO()), contextlib.redirect_stderr(StringIO()):
                self.assertEqual(main([str(EX / "cnbpct_dlpno.csv"), "--electronic", "--tolerance", "0.5",
                                       "--energy-sd", "0.5", "--draws", "1000", "-o", str(Path(d) / "out")]), 0)
                self.assertEqual(main([str(EX / "two_state.csv"), "-o", str(Path(d) / "plain")]), 0)
            page = (Path(d) / "out" / "report.html").read_text(encoding="utf-8")
            plain = (Path(d) / "plain" / "report.html").read_text(encoding="utf-8")
        checks = """
         if(by("robust").hidden)throw Error("robust hidden");
         if(!by("budgetbody").textContent.includes("kcal/mol in either direction"))throw Error("budget text");
         if(!by("noisebody").textContent.includes("5th to 95th percentiles"))throw Error("noise text");
         if(by("lowest").rows.length<1)throw Error("lowest table");
         if(/[–—·]/.test(document.body.innerText))throw Error("dash or middle dot in the rendered page");
        """
        self.assertEqual(run_probe(page, checks), "pass")
        self.assertEqual(run_probe(plain, 'if(!by("robust").hidden)throw Error("shown without data");'), "pass")

    def test_report_from_crest_import_draws_xyz_geometries(self):
        from conformerlens.crest import main as crest
        with tempfile.TemporaryDirectory() as d:
            with contextlib.redirect_stdout(StringIO()), contextlib.redirect_stderr(StringIO()):
                self.assertEqual(crest([str(EX / "crest_format" / "cnbpct_ensemble.xyz"), "--properties",
                                        str(EX / "crest_format" / "dipoles_b3lyp.csv"), "--molecule-id", "m",
                                        "--property-protocol", "B3LYP", "-o", str(Path(d) / "lens")]), 0)
                self.assertEqual(main([str(Path(d) / "lens" / "conformers.csv"), "--electronic",
                                       "-o", str(Path(d) / "out")]), 0)
            page = (Path(d) / "out" / "report.html").read_text(encoding="utf-8")
        checks = """
         if(by("geometry").hidden)throw Error("geometry hidden");
         if(by("mean").textContent!=="4.365 D")throw Error("mean "+by("mean").textContent);
         for(const id of ["geomA","geomB"]){const g=by(id);
          if(!g.getContext("2d").getImageData(0,0,g.width,g.height).data.some(x=>x>0))throw Error("empty "+id)}
        """
        self.assertEqual(run_probe(page, checks), "pass")


if __name__ == "__main__":
    unittest.main()

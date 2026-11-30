"""Cross-check the browser nutrient manager against the Python package."""
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import nnls

import hydroloop as hl

JS = Path(__file__).resolve().parent.parent / "web" / "nutrients.js"
pytestmark = pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
HOAGLAND = {"N": 210, "K": 235, "Ca": 200, "P": 31, "S": 64, "Mg": 48.6}
FOUR = ["potassium nitrate", "calcium nitrate tetrahydrate", "magnesium sulfate heptahydrate", "monopotassium phosphate"]


def js(expr, *args):
    script = "const N=require(process.argv[1]);const a=JSON.parse(process.argv[2]);console.log(JSON.stringify(" + expr + "))"
    out = subprocess.run(["node", "-e", script, str(JS), json.dumps(args)], capture_output=True, text=True)
    if out.returncode != 0:
        errors = [line for line in out.stderr.splitlines() if line.startswith("Error:")]
        raise RuntimeError(errors[0] if errors else out.stderr)
    return json.loads(out.stdout)


def close(got, want, rel=1e-9, abs_=1e-9):
    assert set(got) == set(want)
    for k in want:
        assert got[k] == pytest.approx(want[k], rel=rel, abs=abs_), k


def test_salt_table_matches_python():
    assert js("N.SALTS") == hl.SALTS
    for salt in hl.SALTS:
        close(js("N.saltContent(a[0])", salt), hl.salt_content(salt), rel=1e-12)


@pytest.mark.parametrize("seed", range(12))
def test_nnls_matches_scipy(seed):
    rng = np.random.default_rng(seed)
    m, n = int(rng.integers(3, 9)), int(rng.integers(2, 8))
    A = rng.normal(size=(m, n))
    b = rng.normal(size=m)
    want, _ = nnls(A, b)
    got = np.array(js("N.nnls(a[0], a[1])", A.tolist(), b.tolist()))
    assert got.min() >= 0
    assert np.linalg.norm(A @ got - b) == pytest.approx(np.linalg.norm(A @ want - b), rel=1e-9, abs=1e-12)
    assert got == pytest.approx(want, rel=1e-7, abs=1e-9)


def test_solve_recipe_matches_python():
    got = js("N.solveRecipe(a[0], a[1])", HOAGLAND, FOUR)
    want = hl.solve_recipe(HOAGLAND, FOUR)
    close(got["salts_g_per_l"], want.salts_g_per_l, rel=1e-8)
    close(got["achieved_mg_l"], want.achieved_mg_l, rel=1e-8)
    close(got["error_mg_l"], want.error_mg_l, rel=1e-6, abs_=1e-7)


@pytest.mark.parametrize("current, salts", [
    ({"N": 150, "K": 170, "Ca": 180, "P": 24, "S": 58, "Mg": 42}, FOUR),
    ({"N": 150, "K": 260, "Ca": 180, "P": 24, "S": 58, "Mg": 42}, list(hl.SALTS)),
    ({"N": 210, "K": 235, "Ca": 200, "P": 31, "S": 64, "Mg": 48.6}, FOUR),
    ({"N": 0, "K": 0, "Ca": 0, "P": 0, "S": 0, "Mg": 0}, FOUR),
])
def test_correction_matches_python(current, salts):
    got = js("N.correction(a[0], a[1], a[2], 250)", current, HOAGLAND, salts)
    want = hl.correction(current, HOAGLAND, salts, 250)
    close(got["salts_g"], want.salts_g, rel=1e-7, abs_=1e-7)
    close(got["after_mg_l"], want.after_mg_l, rel=1e-8)
    close(got["excess_mg_l"], want.excess_mg_l)
    close(got["untargeted_mg_l"], want.untargeted_mg_l, rel=1e-7, abs_=1e-9)


def test_uptake_and_forecast_match_python():
    assays = pd.DataFrame({"day": [0, 7], "element": ["N", "N"], "mg_l": [205.0, 150.0]})
    additions = pd.DataFrame({"day": [3], "element": ["N"], "mg": [1200.0]})
    want = hl.uptake_rates(assays, 100, additions).loc["N", "uptake_mg_day"]
    got = js("N.uptake(205, 150, 7, 100, 1200)")
    assert got == pytest.approx(want, rel=1e-12)
    assert js("N.daysToThreshold(150, 30, a[0], 100)", got) == pytest.approx(hl.days_to_threshold(150, 30, want, 100), rel=1e-12)
    assert js("N.daysToThreshold(20, 30, 5, 100)") == 0


@pytest.mark.parametrize("expr, message", [
    ("N.correction({N: 1}, {N: 10}, ['potassium chloride'], 10)", "no listed salt supplies N"),
    ("N.correction({}, {N: 10}, ['potassium nitrate'], 10)", "current concentration missing"),
    ("N.correction({N: 1}, {N: 10}, ['potassium nitrate'], 0)", "volume_l must be positive"),
    ("N.correction({N: 1}, {N: 0}, ['potassium nitrate'], 1)", "targets must be positive"),
    ("N.uptake(1, 1, 0, 10, 0)", "days between assays"),
])
def test_bad_inputs_are_rejected(expr, message):
    with pytest.raises(RuntimeError, match=message):
        js(expr)

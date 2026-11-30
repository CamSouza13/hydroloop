/* Nutrient manager. JavaScript port of hydroloop.nutrients.
   Tested against the Python package (tests/test_web_nutrients.py). */
(function (root) {
  "use strict";
  var ATOMIC_MASS = { H: 1.008, B: 10.81, C: 12.011, N: 14.007, O: 15.999, Na: 22.990, Mg: 24.305, Si: 28.085, P: 30.974,
    S: 32.06, Cl: 35.45, K: 39.098, Ca: 40.078, Mn: 54.938, Fe: 55.845, Cu: 63.546, Zn: 65.38, Mo: 95.95 };
  var SALTS = { "potassium nitrate": "KNO3", "calcium nitrate tetrahydrate": "Ca(NO3)2(H2O)4",
    "magnesium sulfate heptahydrate": "MgSO4(H2O)7", "monopotassium phosphate": "KH2PO4",
    "monoammonium phosphate": "NH4H2PO4", "potassium sulfate": "K2SO4", "ammonium nitrate": "NH4NO3",
    "calcium chloride dihydrate": "CaCl2(H2O)2", "potassium chloride": "KCl", "magnesium nitrate hexahydrate": "Mg(NO3)2(H2O)6" };

  function parseFormula(formula) {
    var stack = [{}], last = null, re = /([A-Z][a-z]?)|(\d+(?:\.\d+)?)|([()])/y, pos = 0, text = String(formula).trim();
    if (!text) throw new Error("empty formula");
    while (pos < text.length) {
      re.lastIndex = pos;
      var tok = re.exec(text);
      if (!tok) throw new Error("cannot parse formula '" + formula + "'");
      pos = re.lastIndex;
      var top = stack[stack.length - 1];
      if (tok[1]) {
        if (!(tok[1] in ATOMIC_MASS)) throw new Error("unknown element '" + tok[1] + "' in '" + formula + "'");
        top[tok[1]] = (top[tok[1]] || 0) + 1; last = ["e", tok[1]];
      } else if (tok[3] === "(") { stack.push({}); last = null; }
      else if (tok[3] === ")") {
        if (stack.length === 1) throw new Error("unbalanced parentheses in '" + formula + "'");
        var g = stack.pop(), parent = stack[stack.length - 1];
        Object.keys(g).forEach(function (el) { parent[el] = (parent[el] || 0) + g[el]; });
        last = ["g", g];
      } else {
        var m = parseFloat(tok[2]);
        if (last === null) throw new Error("misplaced number in '" + formula + "'");
        if (last[0] === "e") top[last[1]] += m - 1; else Object.keys(last[1]).forEach(function (el) { top[el] += last[1][el] * (m - 1); });
        last = null;
      }
    }
    if (stack.length !== 1) throw new Error("unbalanced parentheses in '" + formula + "'");
    return stack[0];
  }
  function molarMass(formula) { var c = parseFormula(formula), s = 0; Object.keys(c).forEach(function (el) { s += ATOMIC_MASS[el] * c[el]; }); return s; }

  /* mg of each nutrient element per gram of salt (H and O omitted). */
  function saltContent(salt) {
    var f = SALTS[salt] || salt, c = parseFormula(f), mm = molarMass(f), out = {};
    Object.keys(c).forEach(function (el) { if (el !== "H" && el !== "O") out[el] = 1000 * c[el] * ATOMIC_MASS[el] / mm; });
    return out;
  }
  function recipeComposition(salts) {
    var out = {};
    Object.keys(salts).forEach(function (s) {
      if (salts[s] < 0) throw new Error("salt masses must be non-negative");
      var c = saltContent(s);
      Object.keys(c).forEach(function (el) { out[el] = (out[el] || 0) + c[el] * salts[s]; });
    });
    return out;
  }

  /* Least squares on a column subset by Householder QR. */
  function lstsq(A, b, cols) {
    var m = A.length, n = cols.length, R = [], y = b.slice(), i, j, k;
    for (i = 0; i < m; i++) { R.push([]); for (j = 0; j < n; j++) R[i].push(A[i][cols[j]]); }
    for (k = 0; k < n; k++) {
      var norm = 0;
      for (i = k; i < m; i++) norm += R[i][k] * R[i][k];
      norm = Math.sqrt(norm);
      if (norm === 0) continue;
      var alpha = R[k][k] > 0 ? -norm : norm, v = [], vv = 0;
      for (i = k; i < m; i++) { v.push(R[i][k]); }
      v[0] -= alpha;
      for (i = 0; i < v.length; i++) vv += v[i] * v[i];
      if (vv === 0) continue;
      for (j = k; j < n; j++) {
        var dot = 0;
        for (i = k; i < m; i++) dot += v[i - k] * R[i][j];
        for (i = k; i < m; i++) R[i][j] -= 2 * dot / vv * v[i - k];
      }
      var dy = 0;
      for (i = k; i < m; i++) dy += v[i - k] * y[i];
      for (i = k; i < m; i++) y[i] -= 2 * dy / vv * v[i - k];
    }
    var x = new Array(n).fill(0);
    for (k = n - 1; k >= 0; k--) {
      var s = y[k];
      for (j = k + 1; j < n; j++) s -= R[k][j] * x[j];
      x[k] = Math.abs(R[k][k]) > 1e-14 ? s / R[k][k] : 0;
    }
    return x;
  }

  /* Non-negative least squares, Lawson and Hanson (1974) active-set method. */
  function nnls(A, b) {
    var m = A.length, n = m ? A[0].length : 0, x = new Array(n).fill(0), passive = [], i, j, it = 0, tol = 1e-12;
    function gradient() {
      var r = b.map(function (bi, row) { var s = bi; for (var c = 0; c < n; c++) s -= A[row][c] * x[c]; return s; });
      var w = new Array(n).fill(0);
      for (j = 0; j < n; j++) for (i = 0; i < m; i++) w[j] += A[i][j] * r[i];
      return w;
    }
    while (it++ < 30 * Math.max(n, 1)) {
      var w = gradient(), best = -1, bestW = tol;
      for (j = 0; j < n; j++) if (passive.indexOf(j) < 0 && w[j] > bestW) { bestW = w[j]; best = j; }
      if (best < 0) break;
      passive.push(best);
      for (;;) {
        var z = lstsq(A, b, passive), ok = true;
        for (i = 0; i < z.length; i++) if (z[i] <= 0) { ok = false; break; }
        if (ok) { x = new Array(n).fill(0); passive.forEach(function (c, k) { x[c] = z[k]; }); break; }
        var alpha = Infinity;
        for (i = 0; i < z.length; i++) if (z[i] <= 0) { var c0 = passive[i]; alpha = Math.min(alpha, x[c0] / (x[c0] - z[i])); }
        passive.forEach(function (c, k) { x[c] += alpha * (z[k] - x[c]); });
        passive = passive.filter(function (c) { if (x[c] <= tol) { x[c] = 0; return false; } return true; });
        if (!passive.length) break;
      }
    }
    return x;
  }

  function design(elements, salts, targets) {
    var content = salts.map(saltContent);
    return elements.map(function (el) { return content.map(function (c) { return (c[el] || 0) / targets[el]; }); });
  }
  function checkTargets(targets) {
    Object.keys(targets).forEach(function (el) { if (!(targets[el] > 0)) throw new Error("targets must be positive"); });
  }

  function solveRecipe(targets, salts) {
    checkTargets(targets);
    var elements = Object.keys(targets), A = design(elements, salts, targets);
    elements.forEach(function (el, i) { if (!A[i].some(function (v) { return v !== 0; })) throw new Error("no listed salt supplies " + el); });
    var x = nnls(A, elements.map(function () { return 1; })), recipe = {};
    salts.forEach(function (s, k) { recipe[s] = x[k]; });
    var achieved = recipeComposition(recipe), error = {}, untargeted = {};
    elements.forEach(function (el) { error[el] = (achieved[el] || 0) - targets[el]; });
    Object.keys(achieved).forEach(function (el) { if (!(el in targets) && achieved[el] > 0) untargeted[el] = achieved[el]; });
    return { salts_g_per_l: recipe, achieved_mg_l: achieved, error_mg_l: error, untargeted_mg_l: untargeted };
  }

  function correction(current, targets, salts, volume) {
    if (!(volume > 0)) throw new Error("volume_l must be positive");
    checkTargets(targets);
    var elements = Object.keys(targets);
    elements.forEach(function (el) {
      if (!(el in current) || current[el] === null || !isFinite(current[el])) throw new Error("current concentration missing for " + el);
      if (current[el] < 0) throw new Error("concentrations must be non-negative");
    });
    var A = design(elements, salts, targets);
    elements.forEach(function (el, i) {
      if (current[el] < targets[el] && !A[i].some(function (v) { return v !== 0; })) throw new Error("no listed salt supplies " + el);
    });
    var x = nnls(A, elements.map(function (el) { return (targets[el] - current[el]) / targets[el]; })), perL = {}, grams = {};
    salts.forEach(function (s, k) { perL[s] = x[k]; grams[s] = x[k] * volume; });
    var added = recipeComposition(perL), after = {}, error = {}, excess = {}, untargeted = {};
    elements.forEach(function (el) {
      after[el] = current[el] + (added[el] || 0); error[el] = after[el] - targets[el];
      if (current[el] > targets[el]) excess[el] = current[el] - targets[el];
    });
    Object.keys(added).forEach(function (el) { if (!(el in targets) && added[el] > 0) untargeted[el] = added[el]; });
    return { salts_g: grams, after_mg_l: after, error_mg_l: error, excess_mg_l: excess, untargeted_mg_l: untargeted };
  }

  /* Mass-balance uptake between two assays of one element. */
  function uptake(start_mg_l, end_mg_l, days, volume, added_mg) {
    if (!(volume > 0)) throw new Error("volume_l must be positive");
    if (!(days > 0)) throw new Error("days between assays must be positive");
    return (start_mg_l * volume + (added_mg || 0) - end_mg_l * volume) / days;
  }
  function daysToThreshold(current, floor, uptakeMgDay, volume) {
    if (!(volume > 0)) throw new Error("volume_l must be positive");
    if (current <= floor) return 0;
    if (uptakeMgDay <= 0) return Infinity;
    return (current - floor) * volume / uptakeMgDay;
  }

  var api = { SALTS: SALTS, molarMass: molarMass, saltContent: saltContent, recipeComposition: recipeComposition, nnls: nnls,
    solveRecipe: solveRecipe, correction: correction, uptake: uptake, daysToThreshold: daysToThreshold, version: "0.1.0" };
  if (typeof module !== "undefined" && module.exports) module.exports = api; else root.Nutrients = api;
})(typeof self !== "undefined" ? self : this);

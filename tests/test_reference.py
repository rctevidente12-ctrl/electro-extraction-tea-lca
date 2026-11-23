"""Checks of the re-implemented engine against the results tabulated in Supplementary Data S1 (submitted version).
Run from the repository root:  python tests/test_reference.py"""
import json, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(ROOT, "src"))
import model as m
ok = True
def check(name, got, ref, tol):
    global ok; good = abs(got - ref) <= tol; ok &= good; print(f"{'ok  ' if good else 'FAIL'} {name}: {got:.6g} (reference {ref:.6g})")
h, e = m.run({}, m.HP), m.run({}, m.EE_REF)
check("HP LCC, USD/kg", h["lcc"], 8.18742890656585, 1e-9); check("HP GWP, kg CO2e/kg", h["gwp"], 4.7459922124656, 1e-9)
check("EE reference LCC", e["lcc"], 7.41931077982386, 1e-9); check("EE reference GWP", e["gwp"], 4.33544197701249, 1e-9)
check("EE reference cell voltage, V", e["cell"]["V"], 2.9652182509756, 1e-12); check("EE reference current efficiency", e["cell"]["CE"], 0.81189, 1e-12)
check("EE reference SEC, kWh/kg", e["SEC"], 6.39579284131766, 1e-9)
# enumeration: 7 cathodes x 3 acid-stable anodes x 7 separators x 6 current densities
ref = json.load(open(os.path.join(ROOT, "data", "reference_enumeration.json")))
pts = [(o["lcc"], o["gwp"], c, me, j) for c in m.CAT for a in m.AN if m.AN[a].get("acid_ok") is not False for me in m.MEM for j in (20, 35, 50, 75, 100, 150)
       for o in [m.run({"j": j}, dict(route="EE", cathode=c, anode=a, membrane=me))]]
feas = [p for p in pts if p[0] < 30]
front = sorted(p for p in feas if not any(q[0] <= p[0] and q[1] <= p[1] and (q[0] < p[0] or q[1] < p[1]) for q in feas))
check("designs enumerated", len(pts), 882, 0); check("feasible designs below 30 USD/kg", len(feas), 623, 0); check("points on the 2-D Pareto front", len(front), 19, 0)
d = max(abs(a[0] - b[0]) + abs(a[1] - b[1]) for a, b in zip(sorted((round(p[0], 3), round(p[1], 3)) for p in feas), sorted(map(tuple, ref["ENUM"]))))
check("largest deviation over the 623 feasible designs", d, 0.0, 1e-9)
# first 2,000 Monte Carlo draws of the submitted analysis (inputs and outputs as stored in sheet 18_MC_Draws)
mc = json.load(open(os.path.join(ROOT, "data", "reference_mc_draws_first2000.json"))); H = mc["header"]; worst = 0.0
for r in mc["rows"]:
    p = {k: float(v) for k, v in zip(H[1:109], r[1:109])}; hh, ee = m.run(p, m.HP), m.run(p, m.EE_REF)
    for g, f in zip((hh["lcc"], hh["gwp"], ee["lcc"], ee["gwp"], ee["SEC"]), r[109:114]): worst = max(worst, abs(g / float(f) - 1))
check("largest relative deviation over 2,000 stored Monte Carlo draws", worst, 0.0, 1e-9)
print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED"); sys.exit(0 if ok else 1)

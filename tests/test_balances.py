"""Unit tests of the balances behind every result (added in revision, December 2026).
Run from the repository root:  python tests/test_balances.py   (exit code 1 if a test fails)."""
import os, sys, math
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.environ.setdefault("EE_HOME", ROOT); sys.path.insert(0, os.path.join(ROOT, "src"))
import model as m
BASE = dict(yield_mode="ph", pH_cath=9.5)
def run(d, **over):
    p = dict(m.P0); p.update(BASE); p.update(over); return m.run(p, d), p
FAIL = []
def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (f"  ({detail})" if detail else "")); (None if ok else FAIL.append(name))
ee, p = run(m.EE_REF); hp, _ = run(m.HP); b = ee["bal"]
# 1. Faraday balance: charge = hydroxide demand x F / current efficiency; hydrogen = charge / 2F
check("Faraday: Q = n_OH F / CE", math.isclose(ee["Q"], b["nOH"] * m.F / ee["cell"]["CE"], rel_tol=1e-12))
check("Faraday: H2 = Q / 2F", math.isclose(ee["h2_kg"], ee["Q"] / (2 * m.F) * 2.016 / 1000, rel_tol=1e-12))
check("Electrode area: A = Q / (t_op 3600 j 10)", math.isclose(ee["A"], ee["Q"] / (p["t_op"] * 3600) / (p["j"] * 10), rel_tol=1e-12))
# 2. Hydroxide demand (Eq. 1) is the sum of its three parts
check("Eq. 1: n_OH = n_H + n_imp + n_MHP", math.isclose(b["nOH"], b["nH"] + b["nImp"] + b["nMhp"], rel_tol=1e-12))
# 3. Mass balance of every metal: dissolved = in MHP + left in solution (non-negative), recovered <= dissolved
for k in ("Ni", "Co", "Mn"):
    rec, dis = b["rec"][k], b["dis"][k]
    check(f"Mass balance {k}: 0 <= recovered <= dissolved", 0 <= rec <= dis + 1e-9, f"{rec / dis:.3f} of dissolved")
check("Mass balance: dissolved <= fed", all(b["dis"][k] <= b["M"] * p["w_" + k] + 1e-9 for k in m.MW))
check("Same metal output for both routes (same feed, same pH)", math.isclose(ee["mrec"], hp["mrec"], rel_tol=1e-12))
# 4. NaOH and sodium sulfate of HP follow the same hydroxide demand
check("HP NaOH = n_OH x 39.997 g/mol x 1.02", math.isclose(hp["flows"]["naoh"], hp["bal"]["nOH"] * 39.997 / 1000 * 1.02, rel_tol=1e-12))
check("HP Na2SO4 = n_OH / 2 x 142.04 g/mol", math.isclose(hp["flows"]["na2so4_out"], hp["bal"]["nOH"] / 2 * 142.04 / 1000, rel_tol=1e-12))
# 5. Energy balance of the cell: V is the sum of its components; cell electricity = Q V / eta_rect
c = ee["cell"]
check("Eq. 2: V = E_rev + eta_c + eta_a + j ASR + V_b", math.isclose(c["V"], c["Erev"] + c["etac"] + c["etaa"] + c["vohm"] + c["vbub"], rel_tol=1e-12))
cell_kwh = ee["Q"] * c["V"] / p["eta_rect"] / 3.6e6
check("Electricity: cell + balance of plant", math.isclose(ee["flows"]["electricity"], cell_kwh + p["e_bop"] * b["M"] / 1000 + p["e_bop_ee"] * b["M"] / 1000, rel_tol=1e-12))
check("Specific energy above the thermodynamic floor", ee["SEC"] > b["nOH"] * m.F * c["Erev"] / 3.6e6 / ee["mrec"])
# 6. Cash-flow root: the levelised conversion cost sets NPV to zero in the tolling case
for name, o in (("cell", ee), ("HP", hp)):
    check(f"LCC root ({name}): |NPV(LCC)| < 1 USD", abs(o["npv_fn"](o["lcc"])) < 1.0, f"NPV = {o['npv_fn'](o['lcc']):.3g} USD")
# 7. Life cycle: GWP equals the sum of its contributions
for name, o in (("cell", ee), ("HP", hp)):
    check(f"GWP = sum of contributions ({name})", math.isclose(o["gwp"], sum(o["gw"].values()), rel_tol=1e-9))
print("ALL TESTS PASSED" if not FAIL else f"{len(FAIL)} TEST(S) FAILED"); sys.exit(1 if FAIL else 0)

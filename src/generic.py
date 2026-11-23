"""Reference cell with generic materials described by 18 descriptors (used to train and test the surrogates).
Descriptor overpotentials are process values at 10 mA/cm2 (the lab-to-process transfer factor is already included)."""
import json, os, numpy as np
import variant, model as m
FEAT = json.load(open(os.path.join(variant.ROOT, "data", "surrogate_mlp_original.json")))["features"]
KEYS = [f["key"] for f in FEAT]; LOW = np.array([f["low"] for f in FEAT]); HIGH = np.array([f["high"] for f in FEAT])
DEFAULT = dict(eta10_c=220 * 1.5, b_c=106, life_c=np.log10(26280), cost_c=64, eta10_a=280 * 1.1, b_a=60, life_a=np.log10(26280), pgm_g=10, asr_m=1.1, perm_m=0.93,
               life_m=np.log10(8000), cost_m=220, j=50, gap=3, H_free=0.3, p_el=0.095, gs=1.0, logM=np.log10(3000))
def run(x, base=None):
    x = dict(zip(KEYS, x)) if not isinstance(x, dict) else x
    m.CAT["_gen"] = dict(eta10=x["eta10_c"], b=x["b_c"], lab_ph=2, substrate="Ni", cost_m2=x["cost_c"], life_h=10 ** x["life_c"])
    m.AN["_gen"] = dict(eta10=x["eta10_a"], b=x["b_a"], substrate="Ti", sub_cost=200, coat=160, pgm="Ir", life_h=10 ** x["life_a"])
    m.MEM["_gen"] = dict(type="AEM", thick_um=75, asr_salt=x["asr_m"], perm=x["perm_m"], cost_m2=x["cost_m"], life_h=10 ** x["life_m"])
    p = dict(base or variant.BASE); p.update(tau_alk=1.0, tau_a=1.0, pgm_load=x["pgm_g"] / 10.0, j=x["j"], gap_c=x["gap"], gap_a=x["gap"], H_free=x["H_free"], p_el=x["p_el"], M_bm=10 ** x["logM"])
    o = m.run(p, dict(route="EE", cathode="_gen", anode="_gen", membrane="_gen", grid_scale=x["gs"]))
    return o["lcc"], o["gwp"], o["SEC"], o["tci"] / 1e6

"""SIT speciation of the reference leachate (revision, December 2026).
Fraction of Ni, Co and Mn precipitated as hydroxide against pH, with PHREEQC (phreeqpython) and the ThermoChimie
SIT database (sit.dat from https://github.com/usgs-coupled/phreeqc3/tree/master/database), separately for the
sodium-bearing NaOH liquor (HP) and the sodium-free cell catholyte (EE).
Usage: EE_HOME=<repo> python revision/speciation_sit.py <path to sit.dat> <out.json>"""
import os, sys, json, numpy as np
ROOT = os.environ.get("EE_HOME", os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, os.path.join(ROOT, "src"))
import model as m
from phreeqpython import PhreeqPython
p = dict(m.P0); p.update(yield_mode="ph", pH_cath=9.5)
b = m.balance(p); V = b["V"] * 1000.0
c = {k: b["mol"][k] / V for k in ("Ni", "Co", "Mn", "Li")}; nH = b["nH"] / V; nImp = b["nImp"] / V
so4 = c["Ni"] + c["Co"] + c["Mn"] + c["Li"] / 2
pp = PhreeqPython(database=sys.argv[1])
def run(route, phs, temp):
    out = []
    for ph in phs:
        na = (nH + nImp) if route == "HP" else 0.0       # Na from neutralising free acid and impurities (HP only)
        s = f"""KNOBS
 -iterations 400
 -step_size 10
 -pe_step_size 2
SOLUTION 1
 units mol/kgw
 temp {temp}
 pH 4.0
 pe 4
 Ni {c['Ni']}
 Co {c['Co']}
 Mn(2) {c['Mn']}
 Li {c['Li']}
 Na {na}
 S(6) {so4 + na / 2} charge
PHASES
 Fix_H+
 H+ = H+
 log_k 0
EQUILIBRIUM_PHASES 1
 Fix_H+ -{ph} {'NaOH' if route == 'HP' else 'H2SO4'} 10
 Ni(OH)2(s) 0 0
 Co(OH)2(s,rose1) 0 0
 Pyrochroite 0 0
SELECTED_OUTPUT
 -reset false
 -pH true
 -ionic_strength true
 -equilibrium_phases Ni(OH)2(s) Co(OH)2(s,rose1) Pyrochroite
END"""
        try: pp.ip.run_string(s)
        except Exception: continue
        so = pp.ip.get_selected_output_array(); d = dict(zip(so[0], so[-1]))
        out.append(dict(pH=float(ph), I=float(d["mu"]), Ni=d["Ni(OH)2(s)"] / c["Ni"], Co=d["Co(OH)2(s,rose1)"] / c["Co"], Mn=d["Pyrochroite"] / c["Mn"]))
    return out
phs = [round(x, 2) for x in np.arange(7.5, 10.51, 0.05)]
res = {f"{r}_{T}": run(r, phs, T) for T in (25, 40) for r in ("HP", "EE")}
json.dump(dict(conc_molL=c, curves=res), open(sys.argv[2], "w"), indent=1)
print("written", sys.argv[2])

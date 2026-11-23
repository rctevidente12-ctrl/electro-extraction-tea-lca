"""Deterministic results: base designs, 87 scenarios, enumeration and Pareto fronts, one-at-a-time sensitivity, break-even values."""
import json, os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import variant, model as m, lca, sampling
B = variant.BASE
IX = dict(acid=lca.cat("ReCiPe 2016 Midpoint (H)", "Terrestrial acidification"), water=lca.cat("ReCiPe 2016 Midpoint (H)", "Water consumption"),
          ced=lca.cat("Cumulative Energy Demand (LHV)", "Non renewable, fossil"), mineral=lca.cat("ReCiPe 2016 Midpoint (H)", "Mineral resource scarcity"))
def ev(over=None, d=None):
    p = dict(B); p.update(over or {}); return m.run(p, d)
def summary(o):
    c = o.get("cell") or {}
    return dict(lcc=o["lcc"], gwp=o["gwp"], npv=o["npv"], tci=o["tci"], fci=o["fci"], opex=o["opex"], SEC=o["SEC"], V=c.get("V"), CE=c.get("CE"), mrec=o["mrec"],
                A=o["A"], Pdc=o["Pdc"], y=o["bal"]["y"], capex_kg=o["capex_kg"], opex_kg=o["opex_kg"], **{k: float(o["imp"][i]) for k, i in IX.items()})
def front(P, keys=(0, 1)):
    return [i for i, p in enumerate(P) if not any(all(q[k] <= p[k] for k in keys) and any(q[k] < p[k] for k in keys) for q in P)]
def root(f, lo, hi, n=80):
    flo = f(lo)
    for _ in range(n):
        mid = (lo + hi) / 2.0
        if (f(mid) > 0) == (flo > 0): lo = mid
        else: hi = mid
    return (lo + hi) / 2.0
if __name__ == "__main__":
    R = dict(variant=variant.NAME, base_overrides=B, lca_mode=lca.MODE)
    DES = {"S01 HP": m.HP, "S02 EE reference": m.EE_REF, "S03 EE porous separator": m.EE_POROUS, "S04 EE 2025 stack": m.EE_2025}
    R["base"] = {}
    for k, d in DES.items():
        o = ev({}, d); s = summary(o)
        s.update(flows_per_kg={a: v / o["mrec"] for a, v in o["flows"].items()}, cap=o["cap"], op=o["op"], gw=o["gw"], cell=o.get("cell"), impacts=[float(x) for x in o["imp"]],
                 rec=o["bal"]["rec"], nOH=o["bal"]["nOH"], feed=o["feed"], rev=o["rev"])
        R["base"][k] = s
    R["indicators"] = [list(c) for c in lca.CATS]
    # scenarios
    R["scenarios"] = []
    for s in json.load(open(os.path.join(variant.ROOT, "data", "scenarios.json"))):
        if s["id"] in variant.SCENARIO_PATCH: s = dict(s, **variant.SCENARIO_PATCH[s["id"]])
        R["scenarios"].append(dict(id=s["id"], group=s["group"], name=s["name"], design=s["design"], overrides=s["overrides"], **summary(ev(s["overrides"], s["design"]))))
    # enumeration: 7 cathodes x 3 acid-stable anodes x 7 separators x 6 current densities
    E = []
    for c in m.CAT:
        for a in m.AN:
            if m.AN[a].get("acid_ok") is False: continue
            for me in m.MEM:
                for j in (20, 35, 50, 75, 100, 150):
                    o = ev({"j": j}, dict(route="EE", cathode=c, anode=a, membrane=me))
                    E.append(dict(cathode=c, anode=a, membrane=me, j=j, lcc=o["lcc"], gwp=o["gwp"], tci=o["tci"], SEC=o["SEC"], V=o["cell"]["V"], CE=o["cell"]["CE"]))
    feas = [e for e in E if e["lcc"] < 30]; P = [(e["lcc"], e["gwp"], e["tci"]) for e in feas]
    f2, f3 = set(front(P)), set(front(P, (0, 1, 2)))
    for i, e in enumerate(feas): e["front2"] = i in f2; e["front3"] = i in f3
    R["enumeration"] = dict(n_all=len(E), n_feasible=len(feas), designs=feas)
    # one-at-a-time: every uncertain parameter at its low and high value
    R["oat"] = []
    for name, d in (("EE-ref", m.EE_REF), ("HP", m.HP)):
        for r in sampling.REG:
            if r["dist"] == "fixed" or r["key"].startswith("logK") or (r["key"] == "pH_cath" and not variant.SAMPLE_PH): continue
            lo, hi = ev({r["key"]: r["low"]}, d), ev({r["key"]: r["high"]}, d)
            R["oat"].append(dict(design=name, key=r["key"], name=r["name"], low=r["low"], base=r["base"], high=r["high"], lcc_low=lo["lcc"], lcc_high=hi["lcc"],
                                 gwp_low=lo["gwp"], gwp_high=hi["gwp"], npv_low=lo["npv"], npv_high=hi["npv"]))
    # break-even values
    RU = dict(route="EE", cathode="NiEXP", anode="RuO2Cl", membrane="HWK9"); NM = dict(route="EE", cathode="NiMoN", anode="MMO", membrane="HWK9")
    ref = ev({}, m.EE_REF)["lcc"]; hp0 = ev({}, m.HP)      # the comparator is held at its base value in the two parity searches below
    R["breakeven"] = dict(
        p_el_parity=root(lambda x: ev({"p_el": x}, m.EE_REF)["lcc"] - hp0["lcc"], 0.01, 1.0),
        p_naoh_parity=root(lambda x: ev({"p_naoh": x}, m.HP)["lcc"] - ref, 50.0, 2000.0),
        grid_parity_scale=root(lambda x: ev({}, dict(m.EE_REF, grid_scale=x))["gwp"] - hp0["gwp"], 0.0, 5.0),
        pay_bm_npv0_EE=root(lambda x: ev({"pay_bm": x}, m.EE_REF)["npv"], 0.05, 0.95), pay_bm_npv0_HP=root(lambda x: ev({"pay_bm": x}, m.HP)["npv"], 0.05, 0.95),
        life_a_RuO2Cl_parity=root(lambda x: ev({"life_scale_a": x}, RU)["lcc"] - ref, 0.5, 60.0),
        life_c_nano_parity=root(lambda x: ev({"life_scale_c": x}, NM)["lcc"] - ref, 0.2, 60.0),
        dLCC_RuO2Cl=ev({}, RU)["lcc"] - ref)
    # catholyte pH sweep for both yield models (reference cell and HP)
    R["ph_sweep"] = []
    for ph in np.round(np.arange(7.8, 10.01, 0.1), 2):
        for mode in ("fixed", "ph"):
            e, h = m.run({"pH_cath": float(ph), "yield_mode": mode}, m.EE_REF), m.run({"pH_cath": float(ph), "yield_mode": mode}, m.HP)
            R["ph_sweep"].append(dict(pH=float(ph), yield_mode=mode, lcc_EE=e["lcc"], gwp_EE=e["gwp"], lcc_HP=h["lcc"], gwp_HP=h["gwp"], V=e["cell"]["V"], SEC=e["SEC"], mrec=e["mrec"], y=e["bal"]["y"]))
    json.dump(R, open(os.path.join(variant.RES, "core.json"), "w"), indent=0, default=float)
    b = R["base"]; print(variant.NAME, "| HP %.2f USD/kg, %.2f kg CO2e/kg | EE reference %.2f, %.2f | %d feasible of %d, 2-D front %d points"
                         % (b["S01 HP"]["lcc"], b["S01 HP"]["gwp"], b["S02 EE reference"]["lcc"], b["S02 EE reference"]["gwp"], len(feas), len(E), len(f2)))
    print("  break-even:", {k: round(v, 4) for k, v in R["breakeven"].items()})

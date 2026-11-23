"""Process, cost and climate engine for base supply to MHP precipitation from NMC black-mass leachate.

Routes: 'EE' (membrane-divided electro-extraction cell) and 'HP' (NaOH precipitation).
Functional unit: 1 kg Ni+Co+Mn recovered in MHP. Money in USD. Equation numbers refer to the manuscript.

This file is a re-implementation in Python of the deterministic engine. The original Python source was not
archived; this version was written from the JavaScript port of that engine that is embedded in the web
calculator distributed with the study (calculator/Electro-Extraction-Calculator.html), and it reproduces
the tabulated results of Supplementary Data S1 (see tests/)."""
import json, math, os, sys
import numpy as np
ROOT = os.environ.get("EE_HOME", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
_D = json.load(open(os.path.join(ROOT, "data", "registry.json")))
sys.path.insert(0, os.path.join(ROOT, "src"))
import lca
P0, CAT, AN, MEM = _D["P"], _D["CAT"], _D["AN"], _D["MEM"]

F, OZ = 96485.33212, 31.1035
MW = dict(Ni=58.693, Co=58.933, Mn=54.938, Li=6.94, Cu=63.546, Al=26.982, Fe=55.845)
Z = dict(Ni=2, Co=2, Mn=2, Li=1, Cu=2, Al=3, Fe=3)
MW_OH, MW_H2SO4, MW_NA2SO4, MW_NAOH = 17.007, 98.079, 142.04, 39.997
MW_LI2CO3, MW_NA2CO3, LCE_PER_LI = 73.89, 105.99, 5.323
MHP, IMP = ("Ni", "Co", "Mn"), ("Fe", "Al", "Cu")

def crf(r, n): return r * (1 + r) ** n / ((1 + r) ** n - 1)
def tafel(e10, b, j, tau): return tau * (e10 + b * math.log10(max(j, 1e-3) / 10)) / 1000.0

def precip_yield(p):
    """Fraction of dissolved Ni, Co, Mn reporting to MHP. yield_mode:
    'fixed' (submitted version): eP for every metal, independent of catholyte pH;
    'ph': eP times the equilibrium fraction precipitated at the catholyte pH (speciation.py)."""
    if p.get("yield_mode", "fixed") == "fixed": return {k: p["eP"] for k in MHP}
    import speciation
    f = speciation.fraction_precipitated(p, p["pH_cath"])
    return {k: p["eP"] * f[k] for k in MHP}

def balance(p):
    M = p["M_bm"] * 1000.0
    eL = dict(Ni=p["eL_NiCoMn"], Co=p["eL_NiCoMn"], Mn=p["eL_NiCoMn"], Li=p["eL_Li"], Cu=p["eL_Cu"], Al=p["eL_Al"], Fe=p["eL_Fe"])
    dis = {k: M * p["w_" + k] * eL[k] for k in MW}                      # kg/yr dissolved (Eq. 6)
    mol = {k: dis[k] / MW[k] * 1000.0 for k in MW}
    V = M / p["SL"]; nH = p["H_free"] * V * 1000.0                        # leachate m3/yr (Eq. 7), free acid mol/yr
    y = precip_yield(p)
    rec = {k: dis[k] * y[k] * (p["mn_pay_frac"] if k == "Mn" else 1.0) for k in MHP}   # kg/yr in MHP (Eq. 8)
    nImp = sum(Z[k] * mol[k] for k in IMP)
    nMhp = sum(Z[k] * rec[k] / MW[k] * 1000.0 for k in MHP)
    nOH = nH + nImp + nMhp                                               # hydroxide demand, mol/yr (Eq. 1)
    nAcid = (sum(Z[k] * mol[k] for k in MW) + nH) / 2.0 * p["acid_excess"]
    mhp = sum(rec[k] / MW[k] * (MW[k] + 2 * MW_OH) for k in MHP)
    return dict(M=M, dis=dis, mol=mol, V=V, nH=nH, rec=rec, mrec=rec["Ni"] + rec["Co"] + rec["Mn"], nOH=nOH, nImp=nImp, nMhp=nMhp,
                acid=nAcid * MW_H2SO4 / 1000.0, mhp=mhp, y=y)

def anode_cost(p, a):
    c = (a["sub_cost"] + a["coat"]) * p["k_an_cost"]; g = p["pgm_load"] * 10.0
    if a.get("pgm") == "Ru": c += g * p["P_Ru"] / OZ
    elif a.get("pgm") == "Ir": c += g * p["P_Ir"] / OZ
    if a.get("pt_coat"): c += p["pt_load"] * 10.0 * p["P_Pt"] / OZ
    return c

def cell(p, d):
    c, a, m, j = CAT[d["cathode"]], AN[d["anode"]], MEM[d["membrane"]], p["j"]
    Erev = 1.229 - 0.00085 * (p["T_cell"] - 25.0) + 0.05916 * (p["pH_cath"] - p["pH_an"])      # Eq. 3
    e10c = p["eta10_NiMoN"] if d["cathode"] == "NiMoN" else c["eta10"]
    tauc = p["tau_neu"] if c["lab_ph"] == 1 else p["tau_alk"]
    etac = tafel(e10c, c["b"], j, tauc) + 0.5 * p["d_eta_c"]                                    # Eq. 4
    e10a = a["eta40"] - a["b"] * math.log10(4) if a.get("eta10") is None else a["eta10"]
    etaa = tafel(e10a, a["b"], j, p["tau_a"]) + 0.5 * p["d_eta_a"]
    infeasible = a.get("acid_ok") is False and p["pH_an"] < 4
    if m["type"] == "porous": asrm, perm = p["asr_porous"], p["perm_porous"]
    else: asrm = m["asr_salt"] * p["k_so4"]; perm = m["perm"] * (p["perm_scale"] if m["type"] == "AEM" else 1.0)
    asrs = (p["gap_c"] / 10.0) / p["kappa_c"] + (p["gap_a"] / 10.0) / p["kappa_a"]
    asr = asrm + asrs + p["asr_contact"]; vohm = j / 1000.0 * asr
    V = Erev + etac + etaa + vohm + p["v_bubble"]                                               # Eq. 2
    CE = min(perm, 0.995) * (1.0 - p["f_par"])                                                  # Eq. 10
    return dict(V=V, Erev=Erev, etac=etac, etaa=etaa, vohm=vohm, vbub=p["v_bubble"], CE=CE, infeasible=infeasible)

def stack_kg(p, d, repl):
    rc, ra, rm = repl; c, a, m = CAT[d["cathode"]], AN[d["anode"]], MEM[d["membrane"]]; kg = {}
    def add(k, v): kg[k] = kg.get(k, 0.0) + v
    if c["substrate"].startswith("SS"): add("steel", rc * p["m_ss_m2"])
    elif c["substrate"].startswith("Cu"): add("copper", rc * 0.45)
    else: add("nickel", rc * p["m_ni_m2"])
    if "Mo" in d["cathode"]: add("mo", rc * 0.010)
    if a["substrate"] == "Ti":
        add("titanium", ra * p["m_ti_m2"]); pg = ra * p["pgm_load"] * 10.0 / 1000.0
        if a.get("pgm") == "Ru": add("_ru", pg)
        if a.get("pgm") == "Ir": add("_ir", pg)
        if a.get("pt_coat"): add("platinum", ra * p["pt_load"] * 10.0 / 1000.0)
    else: add("nickel", ra * p["m_ni_m2"])
    if m["type"] in ("AEM", "CEM"):
        t = m["thick_um"] * 1e-6; add("psu", rm * t * 1300 * 0.7); add("ptfe", rm * t * 2200 * 0.3)
    else: add("pp", rm * m["thick_um"] * 1e-6 * 950)
    add("metalwork", sum(kg.get(k, 0.0) for k in ("steel", "nickel", "titanium", "copper")))
    add("pp", (rc + rm) / 2.0 * 2.0)
    return kg

def run(pin=None, d=None, grid=None):
    """pin: parameter overrides; d: design dict(route, cathode, anode, membrane and, optionally, grid, grid_scale, li_rec, sell_h2).
    Returns flows and money per year, and LCC, GWP and all impact indicators per kg Ni+Co+Mn in MHP."""
    p = dict(P0); p.update(pin or {}); d = d or EE_REF
    grid = grid or d.get("grid", "el_US-RFC"); gs = d.get("grid_scale", 1.0)
    b = balance(p); M = b["M"]; hrs = p["t_op"]
    acid_leach = b["acid"]; h2o2 = p["h2o2_bm"] * M; heat = p["q_leach"] * M; Ebop = p["e_bop"] * M / 1000.0
    o = dict(bal=b); naoh = na2so4out = na2so4in = 0.0; A = Pdc = Q = 0.0; repl = [0.0, 0.0, 0.0]; cm2 = [0.0, 0.0, 0.0, 0.0]
    if d["route"] == "EE":
        c = cell(p, d); Q = b["nOH"] * F / c["CE"]; I = Q / (hrs * 3600.0); A = I / (p["j"] * 10.0); Pdc = I * c["V"] / 1000.0   # Eq. 15-16
        Ecell = Q * c["V"] / p["eta_rect"] / 3.6e6; Eel = Ecell + Ebop + p["e_bop_ee"] * M / 1000.0                              # Eq. 17
        regen = b["nOH"] / 2.0 * MW_H2SO4 / 1000.0 * p["r_acid"]; acid_buy = max(acid_leach - regen, 0.0); na2so4in = p["na2so4_makeup"] * M   # Eq. 18
        cat, an, mem = CAT[d["cathode"]], AN[d["anode"]], MEM[d["membrane"]]
        life = [cat["life_h"] * p["life_scale_c"], (an.get("life_h") or 100) * p["life_scale_a"], mem["life_h"] * p["life_scale_m"]]
        repl = [A * hrs / L for L in life]
        cm2 = [cat["cost_m2"] * p["k_cat_cost"], anode_cost(p, an), mem["cost_m2"] * p["k_mem_cost"], p["c_frame_m2"]]
        o.update(SEC=Ecell / b["mrec"], cell=c, life=life, infeasible=c["infeasible"])
    else:
        naoh = b["nOH"] * MW_NAOH / 1000.0 * 1.02; acid_buy = acid_leach; na2so4out = b["nOH"] / 2.0 * MW_NA2SO4 / 1000.0
        Eel = Ebop + p["e_na2so4"] * na2so4out; o.update(SEC=0.0, infeasible=False)
    residue = M - sum(b["dis"].values())
    flows = dict(electricity=Eel, h2so4=acid_buy, h2o2=h2o2, naoh=naoh, na2so4_in=na2so4in, na2so4_out=na2so4out, heat=heat, residue=residue, water=p["water_bm"] * M)
    ref = p["C_ref"] * 1e6 * p["cepci_ratio"] * (p["M_bm"] / p["M_ref"]) ** p["n_scale"]                                        # Eq. 19
    cap = dict(leach=ref * p["s_leach"], purification=ref * p["s_purif"])
    if d["route"] == "EE":
        cap["cell_bop"] = ref * p["c_eebop_frac"]
        cap["stack"] = A * sum(cm2) * p["f_stack_inst"] * p["f_ee_inst"] * (1 + p["f_cont_ee"])                                   # Eq. 20
        cap["rectifier"] = Pdc * p["c_rect_kw"] * p["f_ee_inst"] * (1 + p["f_cont_ee"])                                           # Eq. 22
    else: cap["precipitation"] = ref * p["s_prec"]
    li2co3 = soda = rev_li = feed_li = 0.0
    if d.get("li_rec"):                                                  # Li2CO3 from the barren liquor with soda ash
        cap["lithium"] = ref * p["s_li"]
        li2co3 = b["mol"]["Li"] / 2.0 * MW_LI2CO3 / 1000.0 * p["eta_li"]; soda = li2co3 / MW_LI2CO3 * MW_NA2CO3 * p["na2co3_excess"]
        rev_li = li2co3 * p["P_Li2CO3"] * p["pay_li2co3"]; feed_li = M * p["w_Li"] * LCE_PER_LI * p["P_Li2CO3"] * p["pay_bm"]
        flows.update(soda=soda, li2co3=li2co3)
    fci = sum(cap.values()) * p["f_loc"]; wc = p["f_wc"] * fci; tci = fci + wc
    op = {"Electricity": Eel * (p["p_el"] + p["re_share"] * p["ppa_premium"]), "Sulfuric acid": acid_buy / 1000.0 * p["p_h2so4"],
          "Hydrogen peroxide": h2o2 / 1000.0 * p["p_h2o2"], "Natural gas": heat * p["p_ng"], "Sodium hydroxide": naoh / 1000.0 * p["p_naoh"],
          "Sodium sulfate": na2so4in / 1000.0 * p["p_na2so4"] + na2so4out / 1000.0 * p["c_na2so4"], "Residue disposal": residue / 1000.0 * p["c_residue"]}
    if d["route"] == "EE": op["Stack replacement"] = (repl[0] * cm2[0] + repl[1] * cm2[1] + repl[2] * cm2[2]) * p["k_repl"]
    if d.get("li_rec"): op["Soda ash"] = soda / 1000.0 * p["p_na2co3"]
    op["Labour"] = p["n_staff"] * p["wage"]; op["Overhead"] = p["f_overhead"] * op["Labour"]
    op["Maintenance"] = p["f_maint"] * fci; op["Insurance and taxes"] = p["f_ins"] * fci
    opex = sum(op.values()); rec = b["rec"]                                                                                      # Eq. 23
    feed = (M * p["w_Ni"] * p["P_Ni"] + M * p["w_Co"] * p["P_Co"]) * p["pay_bm"] + feed_li
    rev_mhp = rec["Ni"] * p["P_Ni"] * p["pay_Ni"] + rec["Co"] * p["P_Co"] * p["pay_Co"] + rec["Mn"] * p["P_Mn"] * p["pay_Mn"]
    h2_kg = Q / (2.0 * F) * 2.016 / 1000.0 if d["route"] == "EE" else 0.0
    extra = (h2_kg * p["p_h2"] if d.get("sell_h2") else 0.0) + p["credit_45x"] * (opex + feed)        # by-product H2; production credit
    r = p["r"]; n = int(round(p["life"])); nd = int(round(p["dep_years"])); dep = fci / nd
    rev_ni = rec["Ni"] * p["P_Ni"] * p["pay_Ni"]; rev_co = rec["Co"] * p["P_Co"] * p["pay_Co"]; rev_mn = rec["Mn"] * p["P_Mn"] * p["pay_Mn"]
    feed_ni = M * p["w_Ni"] * p["P_Ni"] * p["pay_bm"]; feed_co = M * p["w_Co"] * p["P_Co"] * p["pay_bm"]
    var_cost = sum(v for k, v in op.items() if k not in ("Labour", "Overhead", "Maintenance", "Insurance and taxes"))
    def npv(fee=None, mult=None):
        """fee None: market case (MHP and Li2CO3 sales, feed purchase). fee given: tolling case (no feed, no MHP sales).
        mult: optional per-year price multipliers and availability, dict(ni, co, li, el, avail), for the stochastic cash flows."""
        tot = -0.4 * fci - (0.6 * fci + wc) / (1 + r); nol = 0.0                                                                # Eq. 24
        for t in range(n):
            f = p["ramp"] if t == 0 else 1.0
            if mult is None:
                R = (rev_mhp * f if fee is None else fee * b["mrec"] * f) + rev_li * f; Fd = feed * f if fee is None else 0.0; C = opex * (0.5 + 0.5 * f) if t == 0 else opex
            else:
                av = mult["avail"][t]
                R = (rev_ni * mult["ni"][t] + rev_co * mult["co"][t] + rev_mn + rev_li * mult["li"][t]) * f * av
                Fd = (feed_ni * mult["ni"][t] + feed_co * mult["co"][t] + feed_li * mult["li"][t]) * f * av
                C = (opex - var_cost) + (var_cost + op["Electricity"] * (mult["el"][t] - 1.0)) * av; C = C * (0.5 + 0.5 * f) if t == 0 else C
            e = R - Fd - C + extra * f; taxable = e - (dep if t < nd else 0.0); tax = 0.0
            if taxable < 0: nol += -taxable
            else:
                use = min(nol, 0.8 * taxable); nol -= use; tax = p["tax"] * (taxable - use)
            tot += (e - tax + (wc if t == n - 1 else 0.0)) / (1 + r) ** (t + 2)
        return tot
    lo, hi = -50.0, 150.0                                                                                                        # Eq. 25
    for _ in range(70):
        mid = (lo + hi) / 2.0
        if npv(mid) > 0: hi = mid
        else: lo = mid
    # life cycle impacts (Eq. 26): contributions by flow, 183 indicators
    uel = (1 - p["re_share"]) * gs * lca.u(grid) + p["re_share"] * lca.u("el_wind")
    con = {"Electricity": Eel * uel, "Sulfuric acid": acid_buy * lca.u("h2so4"), "Hydrogen peroxide": h2o2 * lca.u("h2o2"), "Natural gas heat": heat * lca.u("heat_ng"),
           "Sodium hydroxide": naoh * lca.u("naoh"), "Sodium sulfate": na2so4in * lca.u("na2so4"), "Water": flows["water"] * lca.u("water"), "Residue disposal": residue * lca.u("residue")}
    if d["route"] == "EE":
        s = np.zeros(lca.NC)
        for k, v in stack_kg(p, d, repl).items():
            if k in ("_ru", "_ir"): s[lca.GWP] += v * (p["gwp_ru"] if k == "_ru" else p["gwp_ir"])      # literature factors, GWP only
            else: s = s + v * lca.u(k)
        con["Stack replacement"] = s
    if d.get("li_rec"): con["Soda ash"] = soda * lca.u("soda")
    alloc = rev_mhp / (rev_mhp + rev_li) if d.get("li_rec") else 1.0                                                              # Eq. 27
    con = {k: v * alloc / b["mrec"] for k, v in con.items()}
    imp = sum(con.values()); gw = {k: float(v[lca.GWP]) for k, v in con.items()}
    o.update(A=A, Pdc=Pdc, Q=Q, flows=flows, cap=cap, fci=fci, tci=tci, op=op, opex=opex, feed=feed, rev=rev_mhp + rev_li, rev_mhp=rev_mhp, rev_li=rev_li,
             lcc=(lo + hi) / 2.0, npv=npv(None), npv_fn=npv, gwp=float(imp[lca.GWP]), gw=gw, imp=imp, alloc=alloc, h2_kg=h2_kg,
             capex_kg=crf(r, n) * tci / b["mrec"], opex_kg=opex / b["mrec"], mrec=b["mrec"])
    return o

HP = dict(route="HP")
EE_REF = dict(route="EE", cathode="NiEXP", anode="MMO", membrane="HWK9")
EE_POROUS = dict(route="EE", cathode="NiEXP", anode="MMO", membrane="PESPP")
EE_2025 = dict(route="EE", cathode="NiMoN", anode="RuO2Cl", membrane="HWK9")

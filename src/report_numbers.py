"""Every number quoted in the manuscript text and tables, computed from the engine and from results/<variant>/*.json."""
import json, os, sys, numpy as np
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import variant, model as m, lca
from run_core import ev, IX
RES = variant.RES; C = json.load(open(os.path.join(RES, "core.json"))); N = {}
def load(f):
    p = os.path.join(RES, f); return json.load(open(p)) if os.path.exists(p) else None
U, O, ML = load("unc.json"), load("opt.json"), load("ml.json")
b = C["base"]; hp, ee, po, s25 = b["S01 HP"], b["S02 EE reference"], b["S03 EE porous separator"], b["S04 EE 2025 stack"]; S = {s["id"]: s for s in C["scenarios"]}
P = dict(m.P0); P.update(variant.BASE)
# --- base designs
eo = ev({}, m.EE_REF); ho = ev({}, m.HP); bal = eo["bal"]
N["pH_cath"] = P["pH_cath"]; N["yield"] = bal["y"]; N["mrec_t"] = eo["mrec"] / 1000
N["V"], N["CE"], N["SEC"] = ee["V"], ee["CE"], ee["SEC"]; N["Erev"] = eo["cell"]["Erev"]
N["charge_share_product"] = bal["nMhp"] / bal["nOH"]; N["charge_share_free_acid"] = bal["nH"] / bal["nOH"]; N["charge_share_impurities"] = bal["nImp"] / bal["nOH"]
N["SEC_product_DC"] = bal["nMhp"] * m.F / eo["cell"]["CE"] * eo["cell"]["V"] / 3.6e6 / eo["mrec"]
N["SEC_total_DC"] = eo["Q"] * eo["cell"]["V"] / 3.6e6 / eo["mrec"]
for k, d in (("HP", hp), ("EEporous", po), ("EE", ee), ("EE2025", s25)): N["table2_" + k] = dict(tci=d["tci"] / 1e6, opex_kg=d["opex_kg"], lcc=d["lcc"], gwp=d["gwp"], SEC=d["SEC"], npv=d["npv"] / 1e6, V=d["V"], CE=d["CE"])
N["fci_increase_EE_vs_HP"] = ee["fci"] / hp["fci"] - 1; N["lcc_saving"] = 1 - ee["lcc"] / hp["lcc"]; N["gwp_saving"] = 1 - ee["gwp"] / hp["gwp"]
N["HP_conversion_cost_per_kg_BM"] = hp["lcc"] * hp["mrec"] / (P["M_bm"] * 1000)
N["el_share_EE_gwp"] = ee["gw"]["Electricity"] / ee["gwp"]; N["naoh_share_HP_gwp"] = hp["gw"]["Sodium hydroxide"] / hp["gwp"]
N["margin_MHP_minus_BM_per_kg"] = (ee["rev"] - ee["feed"]) / ee["mrec"]
N["naoh_kg_per_kg"] = hp["flows_per_kg"]["naoh"]; N["na2so4_kg_per_kg"] = hp["flows_per_kg"]["na2so4_out"]; N["acid_HP"], N["acid_EE"] = hp["flows_per_kg"]["h2so4"], ee["flows_per_kg"]["h2so4"]
N["porous_gwp_vs_HP"] = po["gwp"] / hp["gwp"] - 1; N["stack2025_anode_life_h"] = m.AN["RuO2Cl"]["life_h"]
if lca.MODE == "full":
    R16 = "ReCiPe 2016 Midpoint (H)"; mids = {"Climate change": lca.GWP, "Acidification": lca.cat(R16, "Terrestrial acidification"), "Freshwater eutrophication": lca.cat(R16, "Freshwater eutrophication"),
        "Fine particulate matter": lca.cat(R16, "Fine particulate matter formation"), "Water consumption": lca.cat(R16, "Water consumption"), "Fossil resource scarcity": lca.cat(R16, "Fossil resource scarcity"),
        "Mineral resource scarcity": lca.cat(R16, "Mineral resource scarcity"), "Human toxicity, cancer": lca.cat(R16, "Human carcinogenic toxicity"), "Human toxicity, non-cancer": lca.cat(R16, "Human non-carcinogenic toxicity"),
        "Freshwater ecotoxicity": lca.cat(R16, "Freshwater ecotoxicity"), "Cumulative energy demand": lca.cat("Cumulative Energy Demand (LHV)", "Non renewable, fossil")}
    N["midpoints_EE_vs_HP"] = {k: ee["impacts"][i] / hp["impacts"][i] - 1 for k, i in mids.items()}; N["midpoints_porous_vs_HP"] = {k: po["impacts"][i] / hp["impacts"][i] - 1 for k, i in mids.items()}
    N["n_midpoints_lower"] = sum(v < 0 for v in N["midpoints_EE_vs_HP"].values())
# --- audit floor (2025 study conditions: pH 8.5 against pH 1)
N["V_for_2kWh_at_90CE"] = 2.0 * 0.9 * 3.6e6 * 0.05869 / (2 * m.F); N["Erev_2025"] = 1.229 - 0.00085 * 15 + 0.05916 * 7.5
# --- validation against published values
val = [("HP conversion cost, USD/kg black mass", N["HP_conversion_cost_per_kg_BM"], 2.05), ("Leach acid, kg/kg black mass", ho["bal"]["acid"] / ho["bal"]["M"], 0.95), ("NaOH, kg/kg black mass", ho["flows"]["naoh"] / ho["bal"]["M"], 1.122),
       ("Cell voltage at 5 mA/cm2, V", ev({"j": 5}, m.EE_REF)["cell"]["V"], 2.2), ("Cell voltage at 50 mA/cm2, V", eo["cell"]["V"], 4.0), ("Specific energy on product charge, kWh/kg (DC)", N["SEC_product_DC"], 3.6),
       ("Current efficiency", eo["cell"]["CE"], 0.8), ("MHP yield, t/t feed", eo["bal"]["mhp"] / eo["bal"]["M"], 900 / 3100), ("Climate saving of recycled against primary metal (basket 22.27 kg CO2e/kg)", 1 - hp["gwp"] / 22.27, 0.8)]
N["validation"] = [dict(check=a, engine=x, reference=r, deviation=x / r - 1, result="within 25%" if abs(x / r - 1) <= 0.25 else "within 50%" if abs(x / r - 1) <= 0.5 else "outside 50%") for a, x, r in val]
N["validation_n"] = len(val); N["validation_within25"] = sum(v["result"] == "within 25%" for v in N["validation"]); N["validation_within50"] = sum(v["result"] == "within 50%" for v in N["validation"])
# --- enumeration, fronts, substitutions
E = C["enumeration"]["designs"]; fr = sorted([e for e in E if e["front2"]], key=lambda e: e["lcc"]); N["n_enum"], N["n_feasible"], N["n_front2"], N["n_front3"] = C["enumeration"]["n_all"], len(E), len(fr), sum(e["front3"] for e in E)
N["front2_cathodes"] = {c: sum(e["cathode"] == c for e in fr) for c in sorted({e["cathode"] for e in fr})}; N["front2_anodes"] = sorted({e["anode"] for e in fr}); N["front2_membranes"] = sorted({e["membrane"] for e in fr})
N["front2_other_points"] = [(e["cathode"], e["membrane"], e["j"]) for e in fr if e["cathode"] != "NiMoN"]
N["front2_low_cost_end"] = (fr[0]["lcc"], fr[0]["gwp"], fr[0]["j"], fr[0]["cathode"], fr[0]["membrane"]); N["front2_low_gwp_end"] = (fr[-1]["lcc"], fr[-1]["gwp"], fr[-1]["j"], fr[-1]["cathode"], fr[-1]["membrane"])
N["front2_all_lower_gwp_than_HP"] = all(e["gwp"] < hp["gwp"] for e in fr); N["front2_cheaper_than_HP_min_j"] = min(e["j"] for e in fr if e["lcc"] < hp["lcc"]); N["front2_n_cheaper_than_HP"] = sum(e["lcc"] < hp["lcc"] for e in fr)
N["front2_not_cheaper_j"] = sorted({e["j"] for e in fr if e["lcc"] >= hp["lcc"]})
_a = [e for e in fr if e["j"] == 100 and e["cathode"] == fr[0]["cathode"] and e["membrane"] == fr[0]["membrane"]][0]      # the cheapest front stack at 100 and at 150 mA/cm2
N["front_100_to_150"] = (_a["lcc"] - fr[0]["lcc"], fr[0]["gwp"] - _a["gwp"]); N["front_js"] = sorted({e["j"] for e in fr})
N["front2_n_lower_gwp"] = sum(e["gwp"] < hp["gwp"] for e in fr); N["front2_n_both"] = sum(e["gwp"] < hp["gwp"] and e["lcc"] < hp["lcc"] for e in fr); N["front2_higher_gwp_js"] = sorted({e["j"] for e in fr if e["gwp"] >= hp["gwp"]})
N["scenario_pH"] = {k: (S[k]["name"], S[k]["lcc"], S[k]["gwp"]) for k in ("S22",)}
N["front3_anodes"] = {a: sum(e["anode"] == a for e in E if e["front3"]) for a in sorted({e["anode"] for e in E if e["front3"]})}
SCORE = dict(NiEXP=0.58, SSM=0.50, NiCoP=0.52, NiMoP2=0.45, NiMoN=0.54, PWMoO2=0.35, NiFePC=0.30); sub = {}
for c in SCORE:
    o = ev({}, dict(m.EE_REF, cathode=c)); sub[c] = dict(score=SCORE[c], V=o["cell"]["V"], lcc=o["lcc"], gwp=o["gwp"])
for k, d in (("RuO2Cl anode", dict(m.EE_REF, anode="RuO2Cl")), ("N115 membrane", dict(m.EE_REF, membrane="N115")), ("PESPP separator", m.EE_POROUS)):
    o = ev({}, d); sub[k] = dict(V=o["cell"]["V"], lcc=o["lcc"], gwp=o["gwp"], CE=o["cell"]["CE"])
N["table3"] = sub; cs = list(SCORE)
N["score_vs_cost_rank_rho"] = float(stats.spearmanr([SCORE[c] for c in cs], [-sub[c]["lcc"] for c in cs]).statistic); N["score_vs_gwp_rank_rho"] = float(stats.spearmanr([SCORE[c] for c in cs], [-sub[c]["gwp"] for c in cs]).statistic)
N["NiMoN_dV"] = sub["NiMoN"]["V"] - sub["NiEXP"]["V"]; N["NiMoN_dGWP"] = sub["NiMoN"]["gwp"] - sub["NiEXP"]["gwp"]; N["SSM_dV"] = sub["SSM"]["V"] - sub["NiEXP"]["V"]
N["breakeven"] = C["breakeven"]; N["RuO2Cl_dLCC_pct"] = C["breakeven"]["dLCC_RuO2Cl"] / ee["lcc"]; N["RuO2Cl_life_needed_h"] = C["breakeven"]["life_a_RuO2Cl_parity"] * 1200; N["NiMoN_life_needed_h"] = C["breakeven"]["life_c_nano_parity"] * 2000
# --- scenarios
g = lambda i, k: S[i][k]
N["scale"] = dict(EE_1000=g("S47", "lcc"), HP_1000=g("S48", "lcc"), EE_10000=g("S49", "lcc"), HP_10000=g("S50", "lcc"), EE_30000=g("S51", "lcc"), HP_30000=g("S52", "lcc"))
N["grids"] = dict(NPCC_EE=g("S31", "gwp"), SG_EE=g("S35", "gwp"), SG_HP=g("S36", "gwp"), ID_EE=g("S39", "gwp"), ID_HP=g("S40", "gwp"), wind_EE=g("S41", "gwp"), wind_HP=g("S42", "gwp"), wind_premium=g("S41", "lcc") - ee["lcc"],
                  ID_vs_HP=g("S39", "gwp") / g("S40", "gwp") - 1, wind_saving=1 - g("S41", "gwp") / hp["gwp"], US_EE=g("S27", "gwp"), TRE_EE=g("S29", "gwp"), WECC_EE=g("S33", "gwp"), DE_EE=g("S37", "gwp"), DE_HP=g("S38", "gwp"))
fa = [s for s in C["scenarios"] if s["overrides"].get("H_free") == 0.1 and s["design"]["route"] == "EE"]; N["free_acid_010"] = (fa[0]["id"], fa[0]["lcc"], fa[0]["gwp"]) if fa else None
N["credit_45x"] = (g("S58", "lcc"), 1 - g("S58", "lcc") / ee["lcc"], g("S58", "npv") / 1e6); N["h2_sold"] = g("S63", "lcc")
N["lithium"] = dict(EE_lcc=g("S65", "lcc"), EE_npv=g("S65", "npv") / 1e6, HP_lcc=g("S64", "lcc"), EE10_lcc=g("S66", "lcc"), EE10_npv=g("S66", "npv") / 1e6, HP10_npv=g("S67", "npv") / 1e6, EE10_pay50_npv=g("S68", "npv") / 1e6, opt_npv=g("S69", "npv") / 1e6, opt_gwp=g("S69", "gwp"), opt_lcc=g("S69", "lcc"))
N["prospective"] = dict(ref2050_EE=g("S75", "gwp"), mid2050_EE=g("S81", "gwp"), mid2050_HP=g("S80", "gwp"), deep2050_EE=g("S87", "gwp"), deep2050_HP=g("S86", "gwp"), deep2050_EE_lcc=g("S87", "lcc"))
N["npv_all_mhp_only_negative"] = all(s["npv"] < 0 for s in C["scenarios"] if not s["design"].get("li_rec")); N["scenario_table"] = {s["id"]: (s["lcc"], s["gwp"], s["npv"] / 1e6) for s in C["scenarios"]}
oat = [o for o in C["oat"] if o["design"] == "EE-ref"]; N["oat_top_lcc"] = [o["key"] for o in sorted(oat, key=lambda o: -max(abs(o["lcc_low"] - ee["lcc"]), abs(o["lcc_high"] - ee["lcc"])))[:5]]
N["oat_top_gwp"] = [o["key"] for o in sorted(oat, key=lambda o: -max(abs(o["gwp_low"] - ee["gwp"]), abs(o["gwp_high"] - ee["gwp"])))[:5]]
N["j_curve_3000"] = {j: ev({"j": j}, m.EE_REF)["lcc"] for j in (20, 35, 50, 75, 100, 150, 200)}
# --- uncertainty
if U:
    ms, rk = U["mc_summary"], U["risk"]; N["mc"] = {d: dict(lcc=(ms[d]["lcc"]["p50"], ms[d]["lcc"]["p5"], ms[d]["lcc"]["p95"]), gwp=(ms[d]["gwp"]["p50"], ms[d]["gwp"]["p5"], ms[d]["gwp"]["p95"]), SEC=(ms[d]["SEC"]["p50"], ms[d]["SEC"]["p5"], ms[d]["SEC"]["p95"]), **rk[d]) for d in ms}
    N["sec_min"] = U.get("sec_min_reference"); N["independent"] = U.get("independent"); K = U["keys"]
    sb = U["sobol"]; S1, ST = np.array(sb["S1"]), np.array(sb["ST"]); N["sobol_sum_S1"] = sb["sum_S1"]; N["sobol_sum_ST"] = sb["sum_ST"]
    N["sobol_top_lcc"] = [(sb["keys"][i], float(S1[i, 0]), float(ST[i, 0])) for i in np.argsort(-ST[:, 0])[:6]]; N["sobol_top_gwp"] = [(sb["keys"][i], float(S1[i, 1]), float(ST[i, 1])) for i in np.argsort(-ST[:, 1])[:6]]
    N["sobol_table"] = {k: [float(S1[i, 0]), float(ST[i, 0]), float(S1[i, 1]), float(ST[i, 1])] for i, k in enumerate(sb["keys"])}
    N["morris_negligible"] = U["morris"].get("n_negligible"); N["n_sampled"] = len(K)
    mo = U["morris"]; N["morris_top10_gwp"] = [K[i] for i in np.argsort(-np.array(mo["gwp"]["mu_star"]))[:10]]; N["morris_top10_lcc"] = [K[i] for i in np.argsort(-np.array(mo["lcc"]["mu_star"]))[:10]]
    co = U["correlation"]["S02 EE reference"]; N["prcc_top_lcc"] = [(K[i], co["prcc_lcc"][i]) for i in np.argsort(-np.abs(co["prcc_lcc"]))[:4]]; N["prcc_top_gwp"] = [(K[i], co["prcc_gwp"][i]) for i in np.argsort(-np.abs(co["prcc_gwp"]))[:4]]
    rs = U["rank_stability"]; top = sorted(rs, key=lambda r: -r["p_lowest_lcc"])[:3]; N["rank_cheapest"] = [(r["cathode"], r["anode"], r["membrane"], r["j"], r["p_lowest_lcc"]) for r in top]
    fam = [r["p_on_front"] for r in rs if r["cathode"] == "NiMoN" and r["anode"] == "MMO" and r["membrane"] in ("HWK9", "CLF50", "CLF25")]; N["rank_family_on_front"] = (min(fam), max(fam))
    N["rank_RuO2Cl_ever_cheapest"] = max(r["p_lowest_lcc"] for r in rs if r["anode"] == "RuO2Cl"); N["rank_NiCoP_on_front"] = sorted(r["p_on_front"] for r in rs if r["cathode"] == "NiCoP" and r["anode"] == "MMO" and r["membrane"] in ("HWK9", "CLF50", "CLF25"))
    N["stochastic"] = {k: {a: v[a] for a in ("p_npv_pos", "p5", "p50", "p95", "mean", "sd", "deterministic")} for k, v in U["stochastic"].items()}
if O:
    N["nsga"] = {}
    for bg in ("2026", "2040", "2050"):
        f, a = O[bg]["front2_grid"], O[bg]["front2_ppa"]; lo = min(f, key=lambda p: p["gwp"]); pop = O[bg]["population"]
        from collections import Counter
        N["nsga"][bg] = dict(cheapest=f[0], lowest_carbon=lo, grid_lcc_range=(min(p["lcc"] for p in f), max(p["lcc"] for p in f)), grid_gwp_range=(min(p["gwp"] for p in f), max(p["gwp"] for p in f)),
            ppa_gwp=(min(p["gwp"] for p in a), max(p["gwp"] for p in a)) if a else None, ppa_lcc=(min(p["lcc"] for p in a), max(p["lcc"] for p in a)) if a else None, n_grid=len(f), n_ppa=len(a),
            pH_range_front=(min(p["pH_cath"] for p in f + a), max(p["pH_cath"] for p in f + a)), H_free_front=(min(p["H_free"] for p in f + a), max(p["H_free"] for p in f + a)), gap_front=(min(p["gap_c"] for p in f + a), max(p["gap_c"] for p in f + a)),
            j_cost_end=f[0]["j"], j_low_carbon=lo["j"], stacks=Counter(f"{p['cathode']}/{p['anode']}/{p['membrane']}" for p in pop).most_common(4),
            small=min(pop, key=lambda p: p["M_bm"]), large=max(pop, key=lambda p: p["M_bm"]))
if ML:
    N["ml"] = {(x["test"] + " | " + x["model"]): (x["r2"], x["mape"], x.get("max_ape")) for x in ML["metrics"] if not x["test"].startswith("cv")}
    for k in ("lcc", "gwp"): cv = [x["r2"] for x in ML["metrics"] if x["test"] == "cv " + k]; N["ml_cv_" + k] = (min(cv), max(cv))
    N["ml_learning"] = ML["learning"]; N["ml_n"] = ML["n"]; N["ml_n_library"] = ML.get("n_library")
N["ph_sweep"] = C["ph_sweep"]
json.dump(N, open(os.path.join(RES, "numbers.json"), "w"), indent=1, default=float)
print("numbers written for", variant.NAME)

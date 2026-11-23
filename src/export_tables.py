"""Result tables of Supplementary Data S1 from results/<variant>/*.json (run report_numbers.py first).
build(wb) adds the sheets to an openpyxl workbook; run as a script it writes results/<variant>/tables.xlsx."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
import variant, model as m
RES = variant.RES; J = lambda f: json.load(open(os.path.join(RES, f)))
REG = {r["key"]: r for r in json.load(open(os.path.join(variant.ROOT, "data", "registry_distributions.json")))}
HEAD = PatternFill("solid", fgColor="DDE6F0"); D4 = [("HP", "S01 HP"), ("EE porous", "S03 EE porous separator"), ("EE reference", "S02 EE reference"), ("EE 2025 stack", "S04 EE 2025 stack")]
def sheet(wb, name, title, sub, header, rows, widths=None):
    ws = wb.create_sheet(name); ws["A1"] = title; ws["A1"].font = Font(bold=True, size=13); ws["A2"] = sub; ws["A2"].alignment = Alignment(wrap_text=False)
    ws["A3"] = "← back to README"; ws["A3"].hyperlink = "#'00_README'!A1"; ws["A3"].font = Font(color="1C5CAB", underline="single")
    for j, h in enumerate(header, 1): c = ws.cell(4, j, h); c.font = Font(bold=True); c.fill = HEAD
    for i, r in enumerate(rows, 5):
        for j, v in enumerate(r, 1): ws.cell(i, j, v if not isinstance(v, (dict, list)) else json.dumps(v))
    ws.freeze_panes = "A5"
    for j in range(1, len(header) + 1): ws.column_dimensions[ws.cell(4, j).column_letter].width = (widths or {}).get(j, 16)
    return ws
def pname(k): return REG[k]["name"] if k in REG else k
def build(wb):
    C, U, O, ML, N = J("core.json"), J("unc.json"), J("opt.json"), J("ml.json"), J("numbers.json"); b = C["base"]; vn = variant.NAME
    note = {"ph95": "precipitation yield coupled to catholyte pH; reference pH 9.5; pH constrained to 9.1 or above", "ph91fixed": "fixed yield 0.97; catholyte pH 9.1", "submitted": "submitted version: fixed yield 0.97; catholyte pH 8.5"}[vn]
    sheet(wb, "05_Validation", "External validation", f"{N['validation_n']} engine outputs against independent published values ({note}).", ["Check", "Engine", "Reference", "Deviation", "Result"],
          [[v["check"], v["engine"], v["reference"], v["deviation"], v["result"]] for v in N["validation"]], {1: 70})
    fl = list(b["S02 EE reference"]["flows_per_kg"]); unit = dict(electricity="kWh", h2so4="kg", h2o2="kg", naoh="kg", na2so4_in="kg", na2so4_out="kg", heat="MJ", residue="kg", water="kg")
    sheet(wb, "06_Streams", "Annual input and output flows", "3,000 t/yr black mass, US-RFC grid; per year and per kg Ni+Co+Mn in MHP.", ["Flow", "Unit"] + [d + ", per yr" for d, _ in D4] + [d + ", per kg" for d, _ in D4],
          [[f, unit.get(f, "")] + [b[k]["flows_per_kg"][f] * b[k]["mrec"] for _, k in D4] + [b[k]["flows_per_kg"][f] for _, k in D4] for f in fl], {1: 22})
    rows = []
    for d, k in D4:
        x = b[k]; rows += [[d, "Metal in MHP, Ni+Co+Mn", "kg/yr", x["mrec"]]] + [[d, f"Precipitation yield, {e}", "-", x["y"][e]] for e in ("Ni", "Co", "Mn")] + [[d, f"Recovered {e}", "kg/yr", x["rec"][e]] for e in ("Ni", "Co", "Mn")] + [[d, "Hydroxide demand", "mol/yr", x["nOH"]]]
        if x["cell"]: rows += [[d, q, u, x["cell"][kk]] for q, u, kk in (("Cell voltage", "V", "V"), ("Reversible voltage", "V", "Erev"), ("Cathode overpotential", "V", "etac"), ("Anode overpotential", "V", "etaa"), ("Ohmic drop", "V", "vohm"), ("Bubble term", "V", "vbub"), ("Current efficiency", "-", "CE"))] + [[d, "Electrode area", "m2", x["A"]], [d, "DC power", "kW", x["Pdc"]], [d, "Specific energy", "kWh/kg", x["SEC"]]]
    sheet(wb, "07_Balance", "Mass, charge and voltage balance", "Base designs.", ["Design", "Quantity", "Unit", "Value"], rows, {2: 30})
    sheet(wb, "08_LCI", "Life cycle inventory", "Per kg Ni+Co+Mn in MHP; stack materials enter through the replacement schedule.", ["Flow", "Unit"] + [d for d, _ in D4], [[f, unit.get(f, "")] + [b[k]["flows_per_kg"][f] for _, k in D4] for f in fl], {1: 22})
    gk = list(b["S02 EE reference"]["gw"]); sheet(wb, "08b_GWP_Contributions", "Climate impact by contributor (Figure 4b)", "kg CO2e per kg Ni+Co+Mn, IPCC 2021 GWP100.", ["Contributor"] + [d for d, _ in D4], [[g] + [b[k]["gw"].get(g, 0.0) for _, k in D4] for g in gk] + [["Total"] + [b[k]["gwp"] for _, k in D4]], {1: 24})
    if b["S02 EE reference"]["impacts"] and b["S02 EE reference"]["impacts"][0] == b["S02 EE reference"]["impacts"][0]:
        sheet(wb, "09_LCIA", "Life cycle impact assessment", "ecoinvent 3.12 cut-off unit scores, 183 indicators, per kg Ni+Co+Mn in MHP.", ["Method", "Category", "Indicator"] + [d for d, _ in D4], [[i[0], i[1], i[2]] + [b[k]["impacts"][n] for _, k in D4] for n, i in enumerate(C["indicators"])], {1: 34, 2: 40, 3: 30})
    ck = list(b["S02 EE reference"]["cap"]); sheet(wb, "10_TEA_Capital", "Capital cost (USD 2025)", "Fixed capital by section; total capital investment includes working capital.", ["Item"] + [d for d, _ in D4],
          [[c] + [b[k]["cap"].get(c, 0.0) for _, k in D4] for c in ck] + [["Fixed capital investment"] + [b[k]["fci"] for _, k in D4], ["Total capital investment"] + [b[k]["tci"] for _, k in D4]], {1: 26})
    ok = list(b["S02 EE reference"]["op"]); sheet(wb, "11_TEA_Opex", "Operating cost and economics", "USD/yr unless stated.", ["Item"] + [d for d, _ in D4],
          [[o] + [b[k]["op"].get(o, 0.0) for _, k in D4] for o in ok] + [[lab] + [b[k][kk] for _, k in D4] for lab, kk in (("Total operating cost", "opex"), ("Operating cost, USD/kg", "opex_kg"), ("Capital charge, USD/kg", "capex_kg"), ("Levelised conversion cost, USD/kg", "lcc"), ("Black-mass purchase", "feed"), ("Revenue", "rev"), ("NPV, USD", "npv"))], {1: 34})
    sheet(wb, "13_Scenarios", "Scenarios", "87 scenarios; overrides replace registry base values.", ["ID", "Group", "Scenario", "Design", "Overrides", "LCC, USD/kg", "GWP, kg CO2e/kg", "NPV, USD", "TCI, USD", "SEC, kWh/kg", "V", "CE", "Metal in MHP, kg/yr"],
          [[s["id"], s["group"], s["name"], s["design"], s["overrides"], s["lcc"], s["gwp"], s["npv"], s["tci"], s["SEC"], s["V"], s["CE"], s["mrec"]] for s in C["scenarios"]], {2: 24, 3: 52, 4: 40, 5: 40})
    sheet(wb, "14_OAT", "One-at-a-time sensitivity", "Each parameter at its registry low and high value, others at base.", ["Design", "Key", "Parameter", "Low", "Base", "High", "LCC at low", "LCC at high", "GWP at low", "GWP at high"],
          [[o["design"], o["key"], o["name"], o["low"], o["base"], o["high"], o["lcc_low"], o["lcc_high"], o["gwp_low"], o["gwp_high"]] for o in C["oat"]], {3: 46})
    mean = dict(p_el_parity="Electricity price (USD/kWh) at which the cell and HP have equal LCC", p_naoh_parity="NaOH price (USD/t) at which the cell and HP have equal LCC", grid_parity_scale="Grid intensity relative to US-RFC at which the cell and HP have equal GWP",
                pay_bm_npv0_EE="Black-mass payable at which NPV = 0, cell", pay_bm_npv0_HP="Black-mass payable at which NPV = 0, HP", life_a_RuO2Cl_parity="Multiple of the demonstrated RuO2-Cl life needed to match MMO on LCC",
                life_c_nano_parity="Multiple of the demonstrated Ni/NiMoN life needed to match Ni mesh on LCC", dLCC_RuO2Cl="LCC increase with the RuO2-Cl anode, USD/kg")
    sheet(wb, "15_Breakeven", "Break-even values", "Roots of the engine.", ["Quantity", "Value", "Meaning"], [[k, v, mean.get(k, "")] for k, v in C["breakeven"].items()], {1: 26, 3: 80})
    sheet(wb, "16_Prospective", "Prospective scenarios", "Cambium-based grid pathways with stack learning (group I of the scenarios).", ["ID", "Scenario", "LCC", "GWP", "NPV"], [[s["id"], s["name"], s["lcc"], s["gwp"], s["npv"]] for s in C["scenarios"] if s["group"].startswith("I")], {2: 46})
    ms = U["mc_summary"]; q = ("mean", "sd", "p5", "p25", "p50", "p75", "p95")
    sheet(wb, "17_MC_Summary", "Monte Carlo summary", f"N = {U['n_mc']:,} correlated Latin hypercube draws of {len(U['keys'])} parameters.", ["Design", "Output"] + [x.upper() for x in q], [[d, o] + [ms[d][o][x] for x in q] for d in ms for o in ms[d]], {1: 44})
    mp = U["mc_plot"]; ds = list(mp); sheet(wb, "17b_MC_Sample", "Monte Carlo sample (Figures 13 and 15)", "3,000 paired draws per design.", ["Draw"] + [f"{d} | {o}" for d in ds for o in ("lcc", "gwp")], [[i + 1] + [mp[d][o][i] for d in ds for o in ("lcc", "gwp")] for i in range(len(mp[ds[0]]["lcc"]))])
    dh = U["mc_draws_head"]; ik = list(dh["inputs"][0]); od = list(dh["outputs"])
    sheet(wb, "18_MC_Draws", "Monte Carlo draws (first 2,000)", "Sampled inputs and outputs of the reference cell and HP.", ["Draw"] + ik + [f"{d} | {o}" for d in od for o in ("lcc", "gwp", "SEC")], [[i + 1] + [r[k] for k in ik] + [dh["outputs"][d][o][i] for d in od for o in ("lcc", "gwp", "SEC")] for i, r in enumerate(dh["inputs"])])
    rk = U["risk"]; sheet(wb, "19_Risk", "Risk metrics", "Probabilities are paired by draw against HP.", ["Design", "LCC P5", "LCC P50", "LCC P95", "GWP P5", "GWP P50", "GWP P95", "P(LCC<HP)", "P(GWP<HP)", "P(both)", "P(GWP<0.8 HP)", "P(NPV>0)", "NPV VaR5", "NPV CVaR5"],
          [[d] + [ms[d][o][x] for o in ("lcc", "gwp") for x in ("p5", "p50", "p95")] + [rk[d][k] for k in ("p_lcc_lt_hp", "p_gwp_lt_hp", "p_both", "p_gwp_lt_08hp", "p_npv_pos", "var5", "cvar5")] for d in rk], {1: 44})
    co = U["correlation"]; sheet(wb, "20_Correlation", "Dependency measures", "Spearman and partial rank correlation coefficients; the imposed rank correlations follow.", ["Design", "Key", "Parameter", "Spearman LCC", "PRCC LCC", "Spearman GWP", "PRCC GWP"],
          [[d, k, pname(k), co[d]["spearman_lcc"][i], co[d]["prcc_lcc"][i], co[d]["spearman_gwp"][i], co[d]["prcc_gwp"][i]] for d in co for i, k in enumerate(U["keys"])] + [[], ["Imposed rank correlations (Iman-Conover)"]] + [list(r) for r in U["imposed"]], {3: 46})
    mo, sb = U["morris"], U["sobol"]
    rows = [["Morris", k, pname(k), mo["lcc"]["mu_star"][i], mo["lcc"]["sigma"][i], mo["gwp"]["mu_star"][i], mo["gwp"]["sigma"][i]] for i, k in enumerate(U["keys"])]
    rows += [["Sobol", k, pname(k), sb["S1"][i][0], sb["ST"][i][0], sb["S1"][i][1], sb["ST"][i][1], sb["ST_lo"][i][0], sb["ST_hi"][i][0], sb["ST_lo"][i][1], sb["ST_hi"][i][1]] for i, k in enumerate(sb["keys"])]
    rows += [["Sobol", "SUM", "Sum over the 25 parameters (unrounded)", sb["sum_S1"][0], sb["sum_ST"][0], sb["sum_S1"][1], sb["sum_ST"][1]]]
    sheet(wb, "21_GSA", "Global sensitivity analysis", f"Morris: r = 30, 4 levels; idx 1 = mu*, idx 2 = sigma; {mo['n_negligible']} of {len(U['keys'])} parameters negligible for both outputs. Sobol: N = {sb['n']:,}, {sb['runs']:,} runs; idx 1 = first order (Saltelli), idx 2 = total order (Jansen).",
          ["Method", "Key", "Parameter", "LCC idx 1", "LCC idx 2", "GWP idx 1", "GWP idx 2", "ST LCC lo", "ST LCC hi", "ST GWP lo", "ST GWP hi"], rows, {3: 46})
    stc = U["stochastic"]; sheet(wb, "22_Stochastic", "Stochastic NPV", "Mean-reverting log prices for Ni, Co, Li2CO3 and electricity, Poisson outages; 5,000 paths; USD.", ["Case", "P(NPV>0)", "P5", "P50", "P95", "Mean", "SD", "Deterministic"], [[k] + [v[x] for x in ("p_npv_pos", "p5", "p50", "p95", "mean", "sd", "deterministic")] for k, v in stc.items()], {1: 44})
    E = C["enumeration"]; sheet(wb, "23_Pareto_Enum", "Materials enumeration", f"{E['n_feasible']} feasible designs of {E['n_all']} (7 cathodes x 3 anodes x 7 separators x 6 current densities).", ["Cathode", "Anode", "Membrane", "j, mA/cm2", "LCC", "GWP", "TCI, USD", "SEC", "V", "CE", "2-D front", "3-D front"],
          [[e[k] for k in ("cathode", "anode", "membrane", "j", "lcc", "gwp", "tci", "SEC", "V", "CE")] + [int(e["front2"]), int(e["front3"])] for e in E["designs"]])
    ks = ("cathode", "anode", "membrane", "j", "gap_c", "pH_cath", "T_cell", "H_free", "M_bm", "re_share", "lcc", "gwp", "tci"); rows = []
    for bg in ("2026", "2040", "2050"):
        for st_, lab in (("front2_grid", "2-D front, grid power"), ("front2_ppa", "2-D front, wind PPA"), ("population", "3-D final population")): rows += [[bg, lab] + [p[k] for k in ks] for p in O[bg][st_]]
    sheet(wb, "24_NSGA2", "NSGA-II results", f"Population 100, 80 generations; catholyte pH range {O['ph_range'][0]}-{O['ph_range'][1]}.", ["Case", "Set"] + list(ks), rows, {2: 24})
    sheet(wb, "25_Rank_Stability", "Rank stability", "1,000 correlated draws x all stacks at 50 and 100 mA/cm2.", ["Cathode", "Anode", "Membrane", "j", "P(lowest LCC)", "P(lowest GWP)", "P(on front)", "LCC P50", "LCC P5", "LCC P95", "GWP P50", "GWP P5", "GWP P95"],
          [[r[k] for k in ("cathode", "anode", "membrane", "j", "p_lowest_lcc", "p_lowest_gwp", "p_on_front", "lcc_p50", "lcc_p5", "lcc_p95", "gwp_p50", "gwp_p5", "gwp_p95")] for r in U["rank_stability"]])
    sheet(wb, "26_Surrogate", "Surrogate models", f"{ML['n']:,} engine runs, 18 descriptors; hold-out 20%; learning curve of the MLP follows.", ["Output / test", "Model", "R2", "MAPE", "Largest error"], [[x["test"], x["model"], x["r2"], x["mape"], x.get("max_ape")] for x in ML["metrics"]] + [[], ["MLP learning curve (LCC)", "training points", "R2", "MAPE"]] + [["", l["n"], l["r2"], l["mape"]] for l in ML["learning"]], {1: 26, 2: 20})
    sheet(wb, "26b_Descriptors", "Surrogate input descriptors", "Training ranges.", ["Key", "Descriptor", "Low", "High"], [[f["key"], f["label"], f["low"], f["high"]] for f in ML["features"]], {2: 50})
    pa = ML["parity"]; sheet(wb, "26c_Parity", "MLP against the engine on the hold-out set (Figure 17)", "1,500 hold-out points.", ["Point"] + [f"{k} {s}" for k in pa for s in ("engine", "MLP")], [[i + 1] + [pa[k][s][i] for k in pa for s in ("engine", "mlp")] for i in range(len(pa["lcc"]["engine"]))])
    js = [5, 10, 20, 35, 50, 75, 100, 150, 200]; P = dict(m.P0); P.update(variant.BASE); cells = []
    for j in js: o = m.run(dict(P, j=j), m.EE_REF)["cell"]; cells.append([j] + [o[k] for k in ("Erev", "etac", "etaa", "vohm", "vbub", "V", "CE")])
    sheet(wb, "F03_Cell_Voltage", "Cell voltage components of the reference stack (Figure 3a)", "V; Figure 3b uses the base designs in 07_Balance.", ["j, mA/cm2", "Reversible", "Cathode overpotential", "Anode overpotential", "Ohmic", "Bubble", "Cell voltage", "Current efficiency"], cells)
    sw = C["ph_sweep"]; sheet(wb, "28_pH_Treatments", "Catholyte pH and precipitation yield", "Reference stack and HP at 3,000 t/yr, US-RFC. yield_mode 'ph': yield = 0.97 x equilibrium fraction precipitated at the catholyte pH; 'fixed': yield 0.97 for all three metals.",
          ["Catholyte pH", "Yield treatment", "Yield Ni", "Yield Co", "Yield Mn", "Metal in MHP, kg/yr", "Cell voltage, V", "SEC, kWh/kg", "LCC cell", "GWP cell", "LCC HP", "GWP HP"], [[r["pH"], r["yield_mode"], r["y"]["Ni"], r["y"]["Co"], r["y"]["Mn"], r["mrec"], r["V"], r["SEC"], r["lcc_EE"], r["gwp_EE"], r["lcc_HP"], r["gwp_HP"]] for r in sw], {2: 16})
if __name__ == "__main__":
    wb = Workbook(); wb.remove(wb.active); build(wb); out = os.path.join(RES, "tables.xlsx"); wb.save(out); print("written", out, len(wb.sheetnames), "sheets")

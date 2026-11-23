"""Figures 3-17 of the manuscript from the results in results/<variant>/ (core.json, unc.json, opt.json, ml.json)."""
import json, os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import variant, model as m, lca
B = variant.BASE; RES = variant.RES; FIG = os.path.join(variant.ROOT, "figs", variant.NAME); os.makedirs(FIG, exist_ok=True)
BLUE, GREEN, ORANGE, GREY, TEAL, YELLOW, RED, PURPLE, DARK, SAND, LIGHT = "#1c5cab", "#2e8b57", "#b8651b", "#6b7785", "#18938b", "#e0a500", "#b33a3a", "#7a4ea3", "#1f2a33", "#dba060", "#d7dde2"
INK2, MUTED, GRID = "#52514e", "#8a8984", "#e6e5e0"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.labelsize": 9, "axes.edgecolor": MUTED,
                     "axes.labelcolor": "#0b0b0b", "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "legend.fontsize": 7.5, "savefig.dpi": 220, "savefig.bbox": "tight", "lines.linewidth": 1.8})
C = json.load(open(os.path.join(RES, "core.json"))); U = json.load(open(os.path.join(RES, "unc.json"))); O = json.load(open(os.path.join(RES, "opt.json"))); ML = json.load(open(os.path.join(RES, "ml.json")))
REG = {r["key"]: r for r in json.load(open(os.path.join(variant.ROOT, "data", "registry_distributions.json")))}
def short(k): return REG[k]["name"].split(" (")[0] if k in REG else k
def ev(over=None, d=None):
    p = dict(B); p.update(over or {}); return m.run(p, d)
def stack_name(c, a, me): return f"{m.CAT[c]['short']} / {m.AN[a]['short']} / {m.MEM[me]['short']}"
def save(fig, n): fig.savefig(os.path.join(FIG, f"Figure_{n:02d}.png")); plt.close(fig)
b = C["base"]; HPb, EEb = b["S01 HP"], b["S02 EE reference"]; PH = ev({}, m.EE_REF)["cell"]["Erev"]
# ---------------- Figure 3: cell voltage
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4)); js = [5, 10, 20, 35, 50, 75, 100, 150, 200]; comp = [("Erev", "Reversible (pH gap)", GREY), ("etac", "Cathode overpotential", GREEN), ("etaa", "Anode overpotential", ORANGE), ("vohm", "Ohmic (electrolyte + AEM)", BLUE), ("vbub", "Bubble", LIGHT)]
bot = np.zeros(len(js)); cells = [ev({"j": j}, m.EE_REF)["cell"] for j in js]
for k, lab, col in comp:
    v = np.array([c[k] for c in cells]); ax[0].bar(range(len(js)), v, bottom=bot, color=col, label=lab, width=0.7); bot += v
ax[0].scatter([0, 4], [2.2, 4.0], marker="D", color=RED, zorder=5, label="Sarangi et al. (2025), 5 & 50 mA/cm²")
ax[0].set_xticks(range(len(js))); ax[0].set_xticklabels(js); ax[0].set_xlabel("Current density, mA/cm²"); ax[0].set_ylabel("Cell voltage, V"); ax[0].set_title("a  Voltage build-up, reference stack"); ax[0].legend(loc="upper left")
names = [("Porous separator\n(incumbent\nclass)", m.EE_POROUS), ("Reference\nNi / MMO /\nAemion+", m.EE_REF), ("2025 stack\nNiMoN / RuO2-Cl /\nAemion+", m.EE_2025)]; bot = np.zeros(3); os_ = [ev({}, d) for _, d in names]
for k, lab, col in comp:
    v = np.array([o["cell"][k] for o in os_]); ax[1].bar(range(3), v, bottom=bot, color=col, width=0.6); bot += v
for i, o in enumerate(os_): ax[1].text(i, bot[i] + 0.05, f"{o['cell']['V']:.2f} V\nCE {o['cell']['CE']:.2f}\n{o['SEC']:.1f} kWh/kg", ha="center", va="bottom", fontsize=8)
v2 = 2.0 * 0.9 * 3.6e6 * 0.05869 / (2 * m.F)      # product charge, pure Ni(OH)2: 2 F per 58.69 g; ax[1].axhline(v2, color=RED, ls=":", lw=1.2)
ax[1].text(0.02, 0.97, f"dotted line: {v2:.2f} V, the voltage needed for 2 kWh/kg Ni at 90% CE", transform=ax[1].transAxes, color=RED, fontsize=7.5, va="top")
ax[1].set_xticks(range(3)); ax[1].set_xticklabels([n for n, _ in names]); ax[1].set_ylim(0, bot.max() + 1.0); ax[1].set_title(f"b  Stacks at 50 mA/cm², 40 °C, catholyte pH {B.get('pH_cath', m.P0['pH_cath']):g}"); save(fig, 3)
# ---------------- Figure 4: cost and climate by contributor
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6)); D4 = [("HP (NaOH)", "S01 HP"), ("EE porous", "S03 EE porous separator"), ("EE reference", "S02 EE reference"), ("EE 2025 stack", "S04 EE 2025 stack")]
grp = [("Capital recovery", DARK, None), ("Electricity", YELLOW, ["Electricity"]), ("NaOH", ORANGE, ["Sodium hydroxide"]), ("Reagents", SAND, ["Sulfuric acid", "Hydrogen peroxide", "Sodium sulfate"]), ("Heat", RED, ["Natural gas"]),
       ("Residue disposal", GREY, ["Residue disposal"]), ("Stack replacement", BLUE, ["Stack replacement"]), ("Labour & overhead", TEAL, ["Labour", "Overhead"]), ("Maintenance, insurance", LIGHT, ["Maintenance", "Insurance and taxes"])]
bot = np.zeros(4)
for lab, col, keys in grp:
    v = np.array([(b[k]["lcc"] - b[k]["opex_kg"]) if keys is None else sum(b[k]["op"].get(q, 0) for q in keys) / b[k]["mrec"] for _, k in D4]); ax[0].bar(range(4), v, bottom=bot, color=col, label=lab, width=0.6); bot += v
for i, (_, k) in enumerate(D4): ax[0].text(i, bot[i] + 0.1, f"{b[k]['lcc']:.2f}", ha="center", fontweight="bold")
ax[0].set_xticks(range(4)); ax[0].set_xticklabels([n for n, _ in D4]); ax[0].set_ylabel("Levelised conversion cost, USD/kg Ni+Co+Mn"); ax[0].set_ylim(0, bot.max() * 1.38); ax[0].legend(ncol=2, loc="upper left"); ax[0].set_title("a  Levelised conversion cost")
gg = [("Electricity", YELLOW), ("Sodium hydroxide", ORANGE), ("Sulfuric acid", SAND), ("Hydrogen peroxide", PURPLE), ("Natural gas heat", RED), ("Stack replacement", BLUE), ("Sodium sulfate", TEAL), ("Water", LIGHT), ("Residue disposal", GREY)]; bot = np.zeros(4)
for lab, col in gg:
    v = np.array([b[k]["gw"].get(lab, 0) for _, k in D4]); ax[1].bar(range(4), v, bottom=bot, color=col, label=lab, width=0.6); bot += v
for i, (_, k) in enumerate(D4): ax[1].text(i, bot[i] + 0.06, f"{b[k]['gwp']:.2f}", ha="center", fontweight="bold")
ax[1].set_xticks(range(4)); ax[1].set_xticklabels([n for n, _ in D4]); ax[1].set_ylabel("GWP100, kg CO2e/kg Ni+Co+Mn"); ax[1].set_ylim(0, bot.max() * 1.42); ax[1].legend(ncol=2, loc="upper left"); ax[1].set_title("b  Climate impact (US-RFC grid)"); save(fig, 4)
# ---------------- Figure 5: midpoints relative to HP (needs the licensed unit scores; skipped in compact mode)
if lca.MODE == "full":
    R16 = "ReCiPe 2016 Midpoint (H)"; mids = [("Climate change", lca.GWP), ("Acidification", lca.cat(R16, "Terrestrial acidification")), ("Freshwater eutrophication", lca.cat(R16, "Freshwater eutrophication")),
        ("Fine particulate matter", lca.cat(R16, "Fine particulate matter formation")), ("Water consumption", lca.cat(R16, "Water consumption")), ("Fossil resource scarcity", lca.cat(R16, "Fossil resource scarcity")),
        ("Mineral resource scarcity", lca.cat(R16, "Mineral resource scarcity")), ("Human toxicity, cancer", lca.cat(R16, "Human carcinogenic toxicity")), ("Human toxicity, non-cancer", lca.cat(R16, "Human non-carcinogenic toxicity")),
        ("Freshwater ecotoxicity", lca.cat(R16, "Freshwater ecotoxicity")), ("Cumulative energy demand", lca.cat("Cumulative Energy Demand (LHV)", "Non renewable, fossil"))]
    fig, ax = plt.subplots(figsize=(10, 4.4)); w = 0.26
    for s, (lab, k, col) in enumerate([("EE porous", "S03 EE porous separator", BLUE), ("EE reference", "S02 EE reference", GREEN), ("EE 2025 stack", "S04 EE 2025 stack", ORANGE)]):
        ax.bar(np.arange(len(mids)) + (s - 1) * w, [100 * (b[k]["impacts"][i] / b["S01 HP"]["impacts"][i] - 1) for _, i in mids], w, color=col, label=lab)
    ax.axhline(0, color=DARK, lw=0.8); ax.set_xticks(range(len(mids))); ax.set_xticklabels([n for n, _ in mids], rotation=35, ha="right"); ax.set_ylabel("Change relative to HP (NaOH), %"); ax.legend()
    ax.set_title("ReCiPe 2016 midpoints and CED: electro-extraction relative to chemical precipitation (US-RFC grid)"); save(fig, 5)
# ---------------- Figure 6: enumeration and 2-D front
E = C["enumeration"]["designs"]; fig, ax = plt.subplots(figsize=(10, 6.4)); mc = dict(zip(m.MEM, [BLUE, GREEN, PURPLE, TEAL, YELLOW, RED, GREY]))
for me in [k for k in m.MEM if k != "_gen"]:
    pts = [e for e in E if e["membrane"] == me]; ax.scatter([e["lcc"] for e in pts], [e["gwp"] for e in pts], s=9, alpha=0.5, color=mc[me], label=f"{m.MEM[me]['short']} ({m.MEM[me]['type']})", linewidths=0)
fr = sorted([e for e in E if e["front2"]], key=lambda e: e["lcc"]); ax.plot([e["lcc"] for e in fr], [e["gwp"] for e in fr], "-o", color=DARK, mfc="white", ms=7, lw=1.3, label="2-D Pareto front")
seen = set()
for e in fr:
    if e["j"] not in seen: seen.add(e["j"]); ax.annotate(f"{e['j']} mA/cm²", (e["lcc"], e["gwp"]), textcoords="offset points", xytext=(-8, -13), ha="right", fontsize=7.5)
ax.scatter([HPb["lcc"]], [HPb["gwp"]], marker="*", s=260, color=ORANGE, zorder=6, label="HP (NaOH) comparator")
ax.set_xlim(min(e["lcc"] for e in E) - 0.9, 18); ax.set_ylim(min(e["gwp"] for e in E) - 0.3, min(max(e["gwp"] for e in E), 9.5)); ax.set_xlabel("Levelised conversion cost, USD/kg Ni+Co+Mn"); ax.set_ylabel("GWP100, kg CO2e/kg Ni+Co+Mn"); ax.legend(ncol=2, loc="upper right")
ax.text(0.62, 0.05, "Stacks on the front:\n" + "\n".join(sorted({stack_name(e["cathode"], e["anode"], e["membrane"]) for e in fr})), transform=ax.transAxes, fontsize=7.5, bbox=dict(boxstyle="round", fc="white", ec=GRID))
ax.set_title(f"Materials Pareto front: {len(E)} feasible stack × current-density combinations (US-RFC, 3,000 t/yr)"); save(fig, 6)
# ---------------- Figure 7: 3-D front
fig = plt.figure(figsize=(8, 6.6)); ax = fig.add_subplot(111, projection="3d"); f3 = [e for e in E if e["front3"]]; rest = [e for e in E if not e["front3"] and e["lcc"] < 18]
ax.scatter([e["lcc"] for e in rest], [e["gwp"] for e in rest], [e["tci"] / 1e6 for e in rest], s=5, color=LIGHT, alpha=0.6)
sc = ax.scatter([e["lcc"] for e in f3], [e["gwp"] for e in f3], [e["tci"] / 1e6 for e in f3], s=42, c=[e["j"] for e in f3], cmap="viridis", edgecolors=DARK, linewidths=0.6, depthshade=False)
ax.set_xlabel("LCC, USD/kg"); ax.set_ylabel("GWP, kg CO2e/kg"); ax.set_zlabel("TCI, MUSD"); ax.view_init(22, 225); fig.colorbar(sc, shrink=0.55, pad=0.02, label="Current density, mA/cm²")
ax.set_title(f"3-D Pareto front (LCC, GWP, TCI): {len(f3)} non-dominated designs"); save(fig, 7)
# ---------------- Figure 8: rank stability
RS = U["rank_stability"]; fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
for a_, key, col, ttl in ((ax[0], "p_lowest_lcc", BLUE, "a  P(lowest cost)"), (ax[1], "p_on_front", TEAL, "b  P(on the cost–climate front)")):
    top = sorted(RS, key=lambda r: -r[key])[:12][::-1]; a_.barh(range(12), [r[key] for r in top], color=col)
    a_.set_yticks(range(12)); a_.set_yticklabels([f"{stack_name(r['cathode'], r['anode'], r['membrane'])}, {r['j']} mA/cm²" for r in top], fontsize=6.5)
    for i, r in enumerate(top): a_.text(r[key] + 0.01, i, f"{r[key]:.2f}", va="center", fontsize=6.5)
    a_.set_xlim(0, 1.0); a_.set_xlabel("Probability over 1,000 correlated draws"); a_.set_title(ttl)
fig.tight_layout(); save(fig, 8)
# ---------------- Figure 9: scenarios
SCN = C["scenarios"]; groups = sorted({s["group"] for s in SCN}); gc = dict(zip(groups, [BLUE, GREEN, ORANGE, PURPLE, TEAL, YELLOW, RED, GREY, "#4a90d9", "#8cc152"])); fig, ax = plt.subplots(figsize=(10, 6))
for s in SCN:
    if s["lcc"] > 15: continue
    ax.scatter(s["lcc"], s["gwp"], marker="s" if s["design"]["route"] == "EE" else "o", s=30, color=gc[s["group"]], edgecolors="white", linewidths=0.4, zorder=3)
for sid in ("S01", "S02", "S03", "S04", "S17", "S20", "S35", "S39", "S41", "S49", "S51", "S58", "S66", "S69", "S87"):
    s = [x for x in SCN if x["id"] == sid][0]
    if s["lcc"] <= 15: ax.annotate(sid, (s["lcc"], s["gwp"]), textcoords="offset points", xytext=(4, 3), fontsize=7)
ax.axvline(HPb["lcc"], color=ORANGE, ls=":", lw=1.2); ax.axhline(HPb["gwp"], color=ORANGE, ls=":", lw=1.2); ax.text(HPb["lcc"] + 0.1, ax.get_ylim()[0] + 0.15, "HP base", color=ORANGE, fontsize=8)
ax.legend(handles=[Line2D([], [], marker="s", ls="", color=gc[g], label=g) for g in groups], ncol=2, loc="upper left", bbox_to_anchor=(0.02, 0.86)); n_off = sum(s["lcc"] > 15 for s in SCN)
ax.set_xlabel("Levelised conversion cost, USD/kg Ni+Co+Mn (negative = Li2CO3 credit exceeds cost)"); ax.set_ylabel("GWP100, kg CO2e/kg Ni+Co+Mn"); ax.set_title(f"87 scenarios in the cost–climate plane (squares EE, circles HP; {n_off} off-scale)"); save(fig, 9)
# ---------------- Figure 10: one-at-a-time tornado
fig, ax = plt.subplots(1, 2, figsize=(12, 5.2)); oat = [o for o in C["oat"] if o["design"] == "EE-ref"]
for a_, key, base, ttl, xl in ((ax[0], "lcc", EEb["lcc"], "a  Cost (EE reference)", f"Change in LCC, USD/kg from base {EEb['lcc']:.2f}"), (ax[1], "gwp", EEb["gwp"], "b  Climate (EE reference)", f"Change in GWP100, kg CO2e/kg from base {EEb['gwp']:.2f}")):
    top = sorted(oat, key=lambda o: -max(abs(o[key + "_low"] - base), abs(o[key + "_high"] - base)))[:15][::-1]
    a_.barh(range(15), [o[key + "_low"] - base for o in top], color=BLUE); a_.barh(range(15), [o[key + "_high"] - base for o in top], color=YELLOW)
    a_.set_yticks(range(15)); a_.set_yticklabels([short(o["key"]) for o in top], fontsize=7.5); a_.axvline(0, color=DARK, lw=0.8); a_.set_xlabel(xl); a_.set_title(ttl)
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=BLUE), plt.Rectangle((0, 0), 1, 1, color=YELLOW)], labels=["parameter at low value", "parameter at high value"], loc="lower center", ncol=2); fig.tight_layout(rect=(0, 0.04, 1, 1)); save(fig, 10)
# ---------------- Figure 11: break-even maps
fig, ax = plt.subplots(1, 3, figsize=(15, 4)); pe = np.linspace(0.03, 0.20, 18); pn = np.linspace(250, 1000, 16)
Z = np.array([[ev({"p_el": x, "p_naoh": y}, m.EE_REF)["lcc"] - ev({"p_el": x, "p_naoh": y}, m.HP)["lcc"] for x in pe] for y in pn])
cf = ax[0].contourf(pe, pn, Z, levels=np.linspace(-2, 2, 11), cmap="RdBu_r", extend="both"); ax[0].contour(pe, pn, Z, levels=[0], colors=DARK, linewidths=1.5); ax[0].plot(m.P0["p_el"], m.P0["p_naoh"], "*", color="k", ms=11)
fig.colorbar(cf, ax=ax[0], label="LCC(EE) − LCC(HP), USD/kg"); ax[0].set_xlabel("Electricity price, USD/kWh"); ax[0].set_ylabel("NaOH price, USD/t (100%)"); ax[0].set_title("a  Cost parity (black line)")
gsx = np.linspace(0, 2.5, 18); cey = np.linspace(0.60, 0.98, 14); ce0 = EEb["CE"]; perm0 = m.P0["perm_scale"]
Z = np.array([[ev({"perm_scale": perm0 * ce / ce0}, dict(m.EE_REF, grid_scale=g))["gwp"] - ev({}, dict(m.HP, grid_scale=g))["gwp"] for g in gsx] for ce in cey])
cf = ax[1].contourf(gsx, cey, Z, levels=np.linspace(-4, 4, 17), cmap="RdBu_r", extend="both"); ax[1].contour(gsx, cey, Z, levels=[0], colors=DARK, linewidths=1.5); ax[1].plot(1.0, ce0, "*", color="k", ms=11)
fig.colorbar(cf, ax=ax[1], label="GWP(EE) − GWP(HP), kg CO2e/kg"); ax[1].set_xlabel("Grid carbon intensity relative to US-RFC"); ax[1].set_ylabel("Current efficiency"); ax[1].set_title("b  Climate parity")
jj = np.linspace(10, 200, 40); scales = [1000, 2000, 3000, 5000, 10000, 20000, 30000]; cm_ = plt.cm.viridis(np.linspace(0, 0.95, len(scales)))
for s_, col in zip(scales, cm_): ax[2].plot(jj, [ev({"j": float(j), "M_bm": s_}, m.EE_REF)["lcc"] for j in jj], color=col, label=f"{s_:,} t/yr")
ax[2].set_xlabel("Current density, mA/cm²"); ax[2].set_ylabel("LCC (EE reference), USD/kg"); ax[2].legend(ncol=2); ax[2].set_title("c  Current density × scale"); fig.tight_layout(); save(fig, 11)
# ---------------- Figure 12: prospective
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4)); yrs = [2026, 2030, 2040, 2050]; SID = {s["id"]: s for s in SCN}
for p_i, (path, ls) in enumerate((("Reference", ":"), ("Mid-case", "--"), ("Deep decarbonisation", "-"))):
    hp_ids = [f"S{70 + 6 * p_i + 2 * k}" for k in range(3)]; ee_ids = [f"S{71 + 6 * p_i + 2 * k}" for k in range(3)]
    for a_, key in ((ax[0], "gwp"), (ax[1], "lcc")):
        a_.plot(yrs, [HPb[key]] + [SID[i][key] for i in hp_ids], ls, color=ORANGE, marker="o", ms=4, label=f"HP – {path}"); a_.plot(yrs, [EEb[key]] + [SID[i][key] for i in ee_ids], ls, color=BLUE, marker="o", ms=4, label=f"EE – {path}")
ax[0].set_ylabel("GWP100, kg CO2e/kg"); ax[0].set_xlabel("Year"); ax[0].legend(loc="lower left"); ax[0].set_title("a  Climate, prospective grid (Cambium-based)"); ax[1].set_ylabel("LCC, USD/kg"); ax[1].set_xlabel("Year"); ax[1].set_title("b  Cost with stack learning"); save(fig, 12)
# ---------------- Figure 13: paired differences from HP
MP = U["mc_plot"]; fig, ax = plt.subplots(1, 2, figsize=(11, 4.8))
for a_, d, col, ttl in ((ax[0], "S02 EE reference", BLUE, "a  EE reference"), (ax[1], "EE optimised + wind PPA", GREEN, "b  EE optimised + wind PPA")):
    dx = np.array(MP[d]["lcc"]) - np.array(MP["S01 HP"]["lcc"]); dy = np.array(MP[d]["gwp"]) - np.array(MP["S01 HP"]["gwp"]); a_.scatter(dx, dy, s=5, alpha=0.4, color=col, linewidths=0); a_.axvline(0, color=DARK, lw=0.8); a_.axhline(0, color=DARK, lw=0.8)
    r = U["risk"][d]; both = r["p_both"]; ch = r["p_lcc_lt_hp"] - both; lg = r["p_gwp_lt_hp"] - both; wo = 1 - both - ch - lg
    for (x, y, ha, va, t, fw) in ((0.02, 0.02, "left", "bottom", f"cheaper & lower GWP\n{100 * both:.1f}%", "bold"), (0.02, 0.98, "left", "top", f"cheaper only\n{100 * ch:.1f}%", "normal"), (0.98, 0.02, "right", "bottom", f"lower GWP only\n{100 * lg:.1f}%", "normal"), (0.98, 0.98, "right", "top", f"worse on both\n{100 * wo:.1f}%", "normal")):
        a_.text(x, y, t, transform=a_.transAxes, ha=ha, va=va, fontsize=8, fontweight=fw)
    a_.set_xlim(np.percentile(dx, 0.5), np.percentile(dx, 99.5)); a_.set_ylim(np.percentile(dy, 0.5), np.percentile(dy, 99.5)); a_.set_xlabel("ΔLCC vs HP (same draw), USD/kg"); a_.set_ylabel("ΔGWP vs HP (same draw), kg CO2e/kg"); a_.set_title(ttl)
save(fig, 13)
# ---------------- Figure 14: Sobol indices
SB = U["sobol"]; S1 = np.array(SB["S1"]); ST = np.array(SB["ST"]); lo = np.array(SB["ST_lo"]); hi = np.array(SB["ST_hi"]); fig, ax = plt.subplots(1, 2, figsize=(12, 5))
for o, (a_, ttl) in enumerate(((ax[0], f"a  Variance of cost (N = {SB['n']:,}; {SB['runs']:,} runs; ΣS1 = {S1[:, 0].sum():.3f})"), (ax[1], f"b  Variance of climate (ΣS1 = {S1[:, 1].sum():.3f})"))):
    top = np.argsort(-ST[:, o])[:14][::-1]; y = np.arange(14)
    a_.barh(y + 0.2, ST[top, o], 0.4, color=BLUE, xerr=[np.maximum(ST[top, o] - lo[top, o], 0), np.maximum(hi[top, o] - ST[top, o], 0)], error_kw=dict(lw=0.8, ecolor=DARK), label="Total order S_T"); a_.barh(y - 0.2, np.maximum(S1[top, o], 0), 0.4, color=YELLOW, label="First order S_1")
    a_.set_yticks(y); a_.set_yticklabels([short(SB["keys"][i]) for i in top], fontsize=7.5); a_.set_xlabel("Sobol index (95% bootstrap interval of S_T)"); a_.legend(loc="lower right"); a_.set_title(ttl)
fig.tight_layout(); save(fig, 14)
# ---------------- Figure 15: Monte Carlo distributions
fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True); names = list(MP); cols = [SAND, BLUE, GREY, PURPLE, TEAL, GREEN]
for a_, key, ttl, xl in ((ax[0], "lcc", f"a  Cost (N = {U['n_mc']:,} correlated LHS draws)", "LCC, USD/kg Ni+Co+Mn"), (ax[1], "gwp", "b  Climate (median, 90% interval)", "GWP100, kg CO2e/kg")):
    for i, d in enumerate(names):
        v = np.array(MP[d][key]); vp = a_.violinplot([v[(v > np.percentile(v, 0.5)) & (v < np.percentile(v, 99.5))]], positions=[i], orientation="horizontal", widths=0.8, showextrema=False)
        for body in vp["bodies"]: body.set_facecolor(cols[i]); body.set_alpha(0.65)
        s = U["mc_summary"][d][key]; a_.plot([s["p5"], s["p95"]], [i, i], color=DARK, lw=1.2); a_.plot(s["p50"], i, "o", color="white", mec=DARK, ms=6); a_.text(s["p50"], i + 0.3, f"{s['p50']:.2f} [{s['p5']:.2f}–{s['p95']:.2f}]", ha="center", fontsize=7)
    a_.set_xlabel(xl); a_.set_title(ttl)
ax[0].set_yticks(range(len(names))); ax[0].set_yticklabels([d.replace(" (NiMoN/MMO/HWK9, 100 mA/cm2)", "\n(NiMoN/MMO/HWK9, 100 mA/cm²)") for d in names], fontsize=8); fig.tight_layout(); save(fig, 15)
# ---------------- Figure 16: NSGA-II fronts
fig, ax = plt.subplots(1, 2, figsize=(12, 4.8)); bgc = {"2026": BLUE, "2040": TEAL, "2050": GREEN}; bgl = {"2026": "2026, US-RFC", "2040": "2040, mid-case", "2050": "2050, deep decarb."}
for bg in ("2026", "2040", "2050"):
    for a_, key in ((ax[0], "front2_grid"), (ax[1], "front2_ppa")):
        pop = [p for p in O[bg]["population"] if p["re_share"] == (0.0 if key == "front2_grid" else 1.0)]; a_.scatter([p["lcc"] for p in pop], [p["gwp"] for p in pop], s=5, alpha=0.25, color=bgc[bg], linewidths=0)
        fr = O[bg][key]; a_.plot([p["lcc"] for p in fr], [p["gwp"] for p in fr], "-o", color=bgc[bg], ms=4, label=f"{bgl[bg]} ({len(fr)} points)")
ax[0].scatter([HPb["lcc"]], [HPb["gwp"]], marker="*", s=200, color=ORANGE, zorder=6, label="HP base (3,000 t/yr)"); ax[1].scatter([], [], marker="*", s=120, color=ORANGE, label="HP base (3,000 t/yr): off-scale")
for a_, ttl in ((ax[0], "a  Grid electricity"), (ax[1], "b  100% wind PPA (+0.01 USD/kWh)")): a_.set_xlim(2.4, 10); a_.set_xlabel("LCC, USD/kg Ni+Co+Mn"); a_.set_ylabel("GWP100, kg CO2e/kg"); a_.legend(loc="upper right"); a_.set_title(ttl)
fig.suptitle("NSGA-II fronts over stack materials, operating window and scale (1,000–30,000 t/yr)", x=0.01, ha="left", fontweight="bold"); fig.tight_layout(); save(fig, 16)
# ---------------- Figure 17: surrogate parity
fig, ax = plt.subplots(1, 4, figsize=(15, 3.6)); lab = dict(lcc="LCC, USD/kg", gwp="GWP, kg CO2e/kg", SEC="SEC, kWh/kg", tci="TCI, MUSD"); r2 = {x["test"]: x["r2"] for x in ML["metrics"] if x["model"] == "MLP 64-64" and x["test"] in lab}
for a_, k in zip(ax, ("lcc", "gwp", "SEC", "tci")):
    e, p = np.array(ML["parity"][k]["engine"]), np.array(ML["parity"][k]["mlp"]); a_.scatter(e, p, s=4, alpha=0.5, color=BLUE, linewidths=0); lim = [np.percentile(e, 0.2), np.percentile(e, 99.8)]; a_.plot(lim, lim, color=RED, lw=0.9); a_.set_xlim(lim); a_.set_ylim(lim)
    a_.set_xlabel(f"Engine {lab[k]}"); a_.set_ylabel("MLP surrogate"); a_.set_title(f"{lab[k].split(',')[0]}: R² = {r2[k]:.3f}")
fig.suptitle(f"MLP surrogate parity on the hold-out set (trained on {int(0.8 * ML['n']):,} of {ML['n']:,} engine runs)", x=0.01, ha="left", fontweight="bold"); fig.tight_layout(); save(fig, 17)
print("figures written to", FIG)
# ---------------- Graphical abstract
from matplotlib.patches import FancyBboxPatch
def graphical_abstract():
    E = C["enumeration"]["designs"]; fr = sorted([e for e in E if e["front2"]], key=lambda e: e["lcc"]); rk = U["risk"]; S = {s["id"]: s for s in C["scenarios"]}
    fig = plt.figure(figsize=(13.2, 5.2)); a0 = fig.add_axes([0.0, 0.0, 0.37, 1.0]); a0.axis("off"); a0.set_xlim(0, 10); a0.set_ylim(0, 10)
    a0.text(0.8, 9.5, "Same MHP product, two ways to make the base", fontsize=11.5, fontweight="bold", color="#1f2a33")
    def box(x, y, w, h, col, txt, tc="white", fs=10.5):
        a0.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.25", fc=col, ec="none")); a0.text(x + w / 2, y + h / 2, txt, ha="center", va="center", color=tc, fontsize=fs, fontweight="bold", linespacing=1.4)
    box(0.4, 4.2, 2.4, 1.6, "#d8dde2", "Black mass\nleachate", "#1f2a33"); box(4.0, 6.3, 5.5, 2.5, BLUE, "Electro-extraction cell\nOH⁻ made at the cathode\nH₂SO₄ regenerated"); box(4.0, 1.2, 5.5, 2.5, ORANGE, "NaOH precipitation\nbought caustic\nNa₂SO₄ waste")
    a0.annotate("", xy=(4.0, 7.5), xytext=(2.8, 5.0), arrowprops=dict(arrowstyle="-|>", color=GREY, lw=1.6)); a0.annotate("", xy=(4.0, 2.5), xytext=(2.8, 5.0), arrowprops=dict(arrowstyle="-|>", color=GREY, lw=1.6))
    a0.text(6.75, 5.0, "vs", ha="center", va="center", fontsize=14, fontweight="bold", color=GREY)
    ax = fig.add_axes([0.42, 0.14, 0.30, 0.70]); ax.scatter([e["lcc"] for e in E], [e["gwp"] for e in E], s=7, color="#d3d9df", zorder=1)
    ax.plot([e["lcc"] for e in fr], [e["gwp"] for e in fr], "-o", color=BLUE, ms=4, lw=1.8, zorder=3, label="Pareto front: Ni/NiMoN | Ir-Ru MMO | Aemion+"); ax.scatter([HPb["lcc"]], [HPb["gwp"]], marker="*", s=260, color=ORANGE, zorder=4, label="NaOH comparator")
    ax.set_xlim(fr[0]["lcc"] - 0.5, fr[0]["lcc"] + 7.0); ax.set_ylim(fr[-1]["gwp"] - 0.35, fr[-1]["gwp"] + 3.9); ax.set_xlabel("Levelised conversion cost, USD/kg Ni+Co+Mn"); ax.set_ylabel("kg CO₂e/kg Ni+Co+Mn")
    ax.set_title(f"{C['enumeration']['n_all']} stack × current-density designs"); ax.legend(loc="upper right", fontsize=7.5)
    a2 = fig.add_axes([0.76, 0.0, 0.24, 1.0]); a2.axis("off"); a2.set_xlim(0, 10); a2.set_ylim(0, 10)
    cards = [(f"−{100 * (1 - EEb['lcc'] / HPb['lcc']):.0f}%", "conversion cost"), (f"−{100 * (1 - EEb['gwp'] / HPb['gwp']):.0f}%", f"GWP (US grid); −{100 * (1 - S['S41']['gwp'] / HPb['gwp']):.0f}% with wind"),
             (f"{100 * rk['S02 EE reference']['p_both']:.0f}%", "of 10,000 draws better on both"), ("Durability", "not activity, ranks materials")]
    for i, (big, small) in enumerate(cards):
        y = 7.75 - i * 2.3; a2.add_patch(FancyBboxPatch((0.6, y), 8.8, 1.95, boxstyle="round,pad=0.02,rounding_size=0.3", fc="#e6eef8", ec="none")); a2.text(1.2, y + 1.25, big, fontsize=17, fontweight="bold", color=BLUE, va="center"); a2.text(1.2, y + 0.48, small, fontsize=9, color="#1f2a33", va="center")
    fig.savefig(os.path.join(FIG, "Graphical_abstract.png"), dpi=220, bbox_inches=None); plt.close(fig)
graphical_abstract()

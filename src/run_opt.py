"""NSGA-II over materials, operating window and scale (population 100, 80 generations, seed 42).
Minimises levelised conversion cost, GWP100 and total capital for three backgrounds: 2026, 2040 Mid-case and 2050 Deep decarbonisation."""
import json, os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import variant, model as m
from run_core import front
B = variant.BASE
CATS = list(m.CAT); ANS = [a for a in m.AN if m.AN[a].get("acid_ok") is not False]; MEMS = list(m.MEM)
NCAT = (len(CATS), len(ANS), len(MEMS), 2)                                   # cathode, anode, membrane, wind PPA (0/1)
LO = np.array([10.0, 1.5, variant.PH_RANGE[0], 25.0, 0.10, 1000.0]); HI = np.array([200.0, 5.0, variant.PH_RANGE[1], 60.0, 0.45, 30000.0])   # j, gap_c, pH, T, H_free, scale
SC = {s["id"]: s for s in json.load(open(os.path.join(variant.ROOT, "data", "scenarios.json")))}
BG = {"2026": ({}, 1.0), "2040": (SC["S79"]["overrides"], SC["S79"]["design"]["grid_scale"]), "2050": (SC["S87"]["overrides"], SC["S87"]["design"]["grid_scale"])}
def decode(g):
    return dict(cathode=CATS[int(g[0])], anode=ANS[int(g[1])], membrane=MEMS[int(g[2])], re_share=float(int(g[3])), j=g[4], gap_c=g[5], pH_cath=g[6], T_cell=g[7], H_free=g[8], M_bm=g[9])
def evaluate(g, bg):
    x = decode(g); over, gs = BG[bg]; p = dict(B); p.update(over); p.update({k: x[k] for k in ("re_share", "j", "gap_c", "pH_cath", "T_cell", "H_free", "M_bm")})
    o = m.run(p, dict(route="EE", cathode=x["cathode"], anode=x["anode"], membrane=x["membrane"], grid_scale=gs))
    return (o["lcc"], o["gwp"], o["tci"] / 1e6)
def nds(F):
    n = len(F); S = [[] for _ in range(n)]; cnt = np.zeros(n, int); fronts = [[]]
    for i in range(n):
        for j in range(n):
            if i == j: continue
            if np.all(F[i] <= F[j]) and np.any(F[i] < F[j]): S[i].append(j)
            elif np.all(F[j] <= F[i]) and np.any(F[j] < F[i]): cnt[i] += 1
        if cnt[i] == 0: fronts[0].append(i)
    k = 0
    while fronts[k]:
        nxt = []
        for i in fronts[k]:
            for j in S[i]:
                cnt[j] -= 1
                if cnt[j] == 0: nxt.append(j)
        fronts.append(nxt); k += 1
    return fronts[:-1]
def crowd(F, idx):
    d = np.zeros(len(idx))
    for k in range(F.shape[1]):
        o = np.argsort(F[idx, k]); d[o[0]] = d[o[-1]] = np.inf; rng_ = F[idx[o[-1]], k] - F[idx[o[0]], k]
        if rng_ > 0: d[o[1:-1]] += (F[idx[o[2:]], k] - F[idx[o[:-2]], k]) / rng_
    return d
def hypervolume2(P, ref):
    P = sorted(p for p in P if p[0] < ref[0] and p[1] < ref[1]); hv = 0.0; best = ref[1]
    for x, y in P:
        if y < best: hv += (ref[0] - x) * (best - y); best = y
    return hv
def nsga2(bg, pop=100, gens=80, seed=42, eta=15.0):
    rng = np.random.default_rng(seed)
    def rand(): return np.concatenate([[rng.integers(0, k) for k in NCAT], LO + rng.random(6) * (HI - LO)])
    G = np.array([rand() for _ in range(pop)]); F = np.array([evaluate(g, bg) for g in G]); allpts = [tuple(f) for f in F]; hv = []
    def rank_crowd(F):
        fr = nds(F); rk = np.zeros(len(F), int); cd = np.zeros(len(F))
        for r, idx in enumerate(fr): idx = np.array(idx); rk[idx] = r; cd[idx] = crowd(F, idx)
        return fr, rk, cd
    fr, rk, cd = rank_crowd(F)
    for gen in range(gens):
        def pick():
            a, b = rng.integers(0, pop, 2); return a if (rk[a] < rk[b] or (rk[a] == rk[b] and cd[a] > cd[b])) else b
        C = []
        while len(C) < pop:
            p1, p2 = G[pick()].copy(), G[pick()].copy()
            for k in range(4):                                            # categorical genes: uniform crossover, random-reset mutation
                if rng.random() < 0.5: p1[k], p2[k] = p2[k], p1[k]
                for q in (p1, p2):
                    if rng.random() < 0.1: q[k] = rng.integers(0, NCAT[k])
            for k in range(6):                                            # continuous genes: SBX crossover, polynomial mutation
                i = 4 + k
                if rng.random() < 0.9:
                    u = rng.random(); beta = (2 * u) ** (1 / (eta + 1)) if u <= 0.5 else (1 / (2 * (1 - u))) ** (1 / (eta + 1))
                    a, b_ = p1[i], p2[i]; p1[i] = 0.5 * ((1 + beta) * a + (1 - beta) * b_); p2[i] = 0.5 * ((1 - beta) * a + (1 + beta) * b_)
                for q in (p1, p2):
                    if rng.random() < 1.0 / 6:
                        u = rng.random(); dl = (2 * u) ** (1 / (eta + 1)) - 1 if u < 0.5 else 1 - (2 * (1 - u)) ** (1 / (eta + 1)); q[i] += dl * (HI[k] - LO[k])
                    q[i] = min(max(q[i], LO[k]), HI[k])
            C += [p1, p2]
        C = np.array(C[:pop]); FC = np.array([evaluate(g, bg) for g in C]); allpts += [tuple(f) for f in FC]
        G2 = np.vstack([G, C]); F2 = np.vstack([F, FC]); fr2 = nds(F2); keep = []
        for idx in fr2:
            if len(keep) + len(idx) <= pop: keep += idx
            else:
                idx = np.array(idx); d = crowd(F2, idx); keep += list(idx[np.argsort(-d)][:pop - len(keep)]); break
        G, F = G2[keep], F2[keep]; fr, rk, cd = rank_crowd(F)
        hv.append(hypervolume2([(f[0], f[1]) for f in F], (30.0, 10.0)))
    return G, F, allpts, hv
if __name__ == "__main__":
    R = dict(variant=variant.NAME, ph_range=variant.PH_RANGE)
    for bg in BG:
        G, F, allpts, hv = nsga2(bg)
        popl = [dict(decode(g), lcc=f[0], gwp=f[1], tci=f[2]) for g, f in zip(G, F)]
        f2 = {}
        for ppa in (0.0, 1.0):
            pts = [(p["lcc"], p["gwp"], i) for i, p in enumerate(popl) if p["re_share"] == ppa]
            f2[str(int(ppa))] = [popl[pts[i][2]] for i in front([(a, b) for a, b, _ in pts])] if pts else []
        R[bg] = dict(population=popl, front2_grid=sorted(f2["0"], key=lambda p: p["lcc"]), front2_ppa=sorted(f2["1"], key=lambda p: p["lcc"]), hypervolume=hv,
                     evaluated=[list(p) for p in allpts[::4]])
        g = R[bg]["front2_grid"]
        if g: print(bg, "grid front: cheapest %.2f USD/kg at %.2f kg CO2e/kg (%s/%s/%s, j %.0f, pH %.2f, %.0f t/yr); lowest-carbon %.2f kg at %.2f USD/kg" % (
            g[0]["lcc"], g[0]["gwp"], g[0]["cathode"], g[0]["anode"], g[0]["membrane"], g[0]["j"], g[0]["pH_cath"], g[0]["M_bm"], min(p["gwp"] for p in g), [p for p in g if p["gwp"] == min(q["gwp"] for q in g)][0]["lcc"]))
        a = R[bg]["front2_ppa"]
        if a: print("    wind PPA front: %.2f-%.2f USD/kg, %.2f-%.2f kg CO2e/kg" % (min(p["lcc"] for p in a), max(p["lcc"] for p in a), min(p["gwp"] for p in a), max(p["gwp"] for p in a)))
    json.dump(R, open(os.path.join(variant.RES, "opt.json"), "w"), default=float)

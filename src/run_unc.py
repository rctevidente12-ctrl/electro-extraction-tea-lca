"""Uncertainty and sensitivity: Monte Carlo (paired draws), risk metrics, rank correlations, Morris screening, Sobol' indices,
rank stability of the stack library and stochastic cash flows.  Usage: python src/run_unc.py [N_MC] [N_SOBOL]"""
import json, os, sys, time, numpy as np
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import variant, model as m, lca, sampling as S, run_gsa
from run_core import IX, front
B = variant.BASE; t0 = time.time()
NMC = int(sys.argv[1]) if len(sys.argv) > 1 else 10000; NSOB = int(sys.argv[2]) if len(sys.argv) > 2 else 2048
OPT = dict(route="EE", cathode="NiMoN", anode="MMO", membrane="HWK9")
DES = {"S01 HP": (m.HP, {}), "S02 EE reference": (m.EE_REF, {}), "S03 EE porous separator": (m.EE_POROUS, {}), "S04 EE 2025 stack": (m.EE_2025, {}),
       "EE optimised (NiMoN/MMO/HWK9, 100 mA/cm2)": (OPT, {"j": 100}), "EE optimised + wind PPA": (OPT, {"j": 100, "re_share": 1.0})}
OUTS = ("lcc", "gwp", "npv", "tci", "SEC", "acid", "water", "ced", "mineral")
def ev(over, d):
    p = dict(B); p.update(over); return m.run(p, d)
R = dict(variant=variant.NAME, keys=S.KEYS, corr=S.CORR, n_mc=NMC)
# ---- Monte Carlo: the same draws for every design (paired)
X = S.sample(NMC, seed=20261019); Y = {}
for name, (d, over) in DES.items():
    y = {k: np.empty(NMC) for k in OUTS}
    for i, x in enumerate(X):
        o = ev(dict(x, **over), d)
        y["lcc"][i], y["gwp"][i], y["npv"][i], y["tci"][i], y["SEC"][i] = o["lcc"], o["gwp"], o["npv"], o["tci"], o["SEC"]
        for k, ii in IX.items(): y[k][i] = o["imp"][ii]
    Y[name] = y
def st(v): return dict(mean=float(np.mean(v)), sd=float(np.std(v)), p5=float(np.percentile(v, 5)), p25=float(np.percentile(v, 25)), p50=float(np.percentile(v, 50)),
                       p75=float(np.percentile(v, 75)), p95=float(np.percentile(v, 95)))
R["mc_summary"] = {d: {k: st(v) for k, v in y.items()} for d, y in Y.items()}
hp = Y["S01 HP"]; R["risk"] = {}
for d, y in Y.items():
    npv = y["npv"]; var5 = np.percentile(npv, 5)
    R["risk"][d] = dict(p_lcc_lt_hp=float(np.mean(y["lcc"] < hp["lcc"])), p_gwp_lt_hp=float(np.mean(y["gwp"] < hp["gwp"])), p_both=float(np.mean((y["lcc"] < hp["lcc"]) & (y["gwp"] < hp["gwp"]))),
                        p_gwp_lt_08hp=float(np.mean(y["gwp"] < 0.8 * hp["gwp"])), p_npv_pos=float(np.mean(npv > 0)), var5=float(var5), cvar5=float(npv[npv <= var5].mean()))
R["mc_draws_head"] = dict(n=2000, inputs=[{k: x[k] for k in S.KEYS + list(S.COMP)} for x in X[:2000]],
                          outputs={d: {k: Y[d][k][:2000].tolist() for k in ("lcc", "gwp", "SEC")} for d in ("S01 HP", "S02 EE reference")})
R["sec_min_reference"] = float(Y["S02 EE reference"]["SEC"].min())
# effect of the imposed rank correlations: the same analysis with independent inputs (reference cell)
XI = S.sample(NMC, seed=20261019, correlated=False); li = np.array([ev(x, m.EE_REF)["lcc"] for x in XI])
R["independent"] = dict(lcc_sd=float(li.std()), lcc_p50=float(np.median(li)), sd_ratio_correlated_over_independent=float(Y["S02 EE reference"]["lcc"].std() / li.std()))
print("MC", round(time.time() - t0)); sys.stdout.flush()
# ---- rank correlations (Spearman and partial rank correlation) of the sampled inputs with cost and climate
XM = np.array([[x[k] for k in S.KEYS] for x in X]); RX = stats.rankdata(XM, axis=0)
def prcc(y):
    ry = stats.rankdata(y); out = np.empty(S.K); A = np.column_stack([RX, np.ones(len(ry))])
    for j in range(S.K):
        Aj = np.delete(A, j, axis=1); ex = RX[:, j] - Aj @ np.linalg.lstsq(Aj, RX[:, j], rcond=None)[0]; ey = ry - Aj @ np.linalg.lstsq(Aj, ry, rcond=None)[0]
        out[j] = np.corrcoef(ex, ey)[0, 1]
    return out
R["correlation"] = {}
for d in ("S02 EE reference", "S01 HP"):
    R["correlation"][d] = dict(spearman_lcc=[float(stats.spearmanr(XM[:, j], Y[d]["lcc"]).statistic) for j in range(S.K)], prcc_lcc=prcc(Y[d]["lcc"]).tolist(),
                               spearman_gwp=[float(stats.spearmanr(XM[:, j], Y[d]["gwp"]).statistic) for j in range(S.K)], prcc_gwp=prcc(Y[d]["gwp"]).tolist())
R["imposed"] = [(a, b, rho, float(stats.spearmanr(XM[:, S.KEYS.index(a)], XM[:, S.KEYS.index(b)]).statistic)) for a, b, rho in S.CORR]
print("correlation", round(time.time() - t0)); sys.stdout.flush()
# ---- Morris screening of the reference cell (r = 30 trajectories, 4 levels; feed at the mean composition)
def morris(d, r=30, levels=4, seed=20261020):
    rng = np.random.default_rng(seed); delta = levels / (2 * (levels - 1)); EE = {o: np.zeros((r, S.K)) for o in ("lcc", "gwp")}
    def f(u):
        o = ev({k: float(S.ppf(S.RK[k], min(max(u[j], 1e-6), 1 - 1e-6))) for j, k in enumerate(S.KEYS)}, d); return o["lcc"], o["gwp"]
    for t in range(r):
        x = rng.integers(0, levels - 1, S.K) / (levels - 1); x = np.where(x + delta > 1, x - delta, x); y0 = f(x)
        for j in rng.permutation(S.K):
            x2 = x.copy(); x2[j] += delta; y1 = f(x2); EE["lcc"][t, j] = (y1[0] - y0[0]) / delta; EE["gwp"][t, j] = (y1[1] - y0[1]) / delta; x, y0 = x2, y1
    return {o: dict(mu_star=np.abs(E).mean(0).tolist(), sigma=E.std(0).tolist()) for o, E in EE.items()}
R["morris"] = morris(m.EE_REF)
_ml, _mg = np.array(R["morris"]["lcc"]["mu_star"]), np.array(R["morris"]["gwp"]["mu_star"])
R["morris"]["n_negligible"] = int(((_ml < 0.05 * _ml.max()) & (_mg < 0.05 * _mg.max())).sum())     # mu* below 5% of the largest, for both outputs
print("morris", round(time.time() - t0)); sys.stdout.flush()
# ---- Sobol' indices of the reference cell (25 parameters)
R["sobol"] = run_gsa.sobol(dict(B), NSOB)
s1, sT = np.array(R["sobol"]["S1"]), np.array(R["sobol"]["ST"]); R["sobol"]["sum_S1"] = s1.sum(0).tolist(); R["sobol"]["sum_ST"] = sT.sum(0).tolist()
print("sobol", round(time.time() - t0), "sum S1", R["sobol"]["sum_S1"]); sys.stdout.flush()
# ---- rank stability: the full stack library at 50 and 100 mA/cm2 in 1,000 correlated draws
XR = S.sample(1000, seed=20261021); STK = [(c, a, me, j) for c in m.CAT for a in m.AN if m.AN[a].get("acid_ok") is not False for me in m.MEM for j in (50, 100)]
L = np.empty((1000, len(STK))); G = np.empty((1000, len(STK)))
for i, x in enumerate(XR):
    for s, (c, a, me, j) in enumerate(STK):
        o = ev(dict(x, j=j), dict(route="EE", cathode=c, anode=a, membrane=me)); L[i, s], G[i, s] = o["lcc"], o["gwp"]
onf = np.zeros(len(STK))
for i in range(1000):
    for s in front(list(zip(L[i], G[i]))): onf[s] += 1
bl, bg = np.bincount(L.argmin(1), minlength=len(STK)), np.bincount(G.argmin(1), minlength=len(STK))
R["rank_stability"] = [dict(cathode=c, anode=a, membrane=me, j=j, p_lowest_lcc=bl[s] / 1000, p_lowest_gwp=bg[s] / 1000, p_on_front=onf[s] / 1000,
                            lcc_p50=float(np.percentile(L[:, s], 50)), lcc_p5=float(np.percentile(L[:, s], 5)), lcc_p95=float(np.percentile(L[:, s], 95)),
                            gwp_p50=float(np.percentile(G[:, s], 50)), gwp_p5=float(np.percentile(G[:, s], 5)), gwp_p95=float(np.percentile(G[:, s], 95))) for s, (c, a, me, j) in enumerate(STK)]
print("rank stability", round(time.time() - t0)); sys.stdout.flush()
# ---- stochastic cash flows: mean-reverting log prices (Eq. 30), Poisson outages; 5,000 paths
def stochastic(npaths=5000, seed=20261022, kappa=0.5, vol=dict(ni=0.30, co=0.45, li=0.45, el=0.15), outage_days=10.0, outages_per_year=1.0):
    rng = np.random.default_rng(seed); n = int(round(m.P0["life"])); step = np.sqrt((1 - np.exp(-2 * kappa)) / (2 * kappa)); M = {}
    for k, sg in vol.items():
        x = np.zeros((npaths, n)); cur = np.zeros(npaths)
        for t in range(n):
            cur = cur * np.exp(-kappa) + sg * step * rng.standard_normal(npaths); x[:, t] = cur
        v = sg ** 2 * (1 - np.exp(-2 * kappa * np.arange(1, n + 1))) / (2 * kappa); M[k] = np.exp(x - 0.5 * v)      # multipliers with mean 1
    av = 1.0 - outage_days * rng.poisson(outages_per_year, (npaths, n)) / 365.0
    cases = {"S02 EE reference": ({}, m.EE_REF), "S01 HP": ({}, m.HP), "EE + Li2CO3, 10,000 t/yr, payable 50%": ({"M_bm": 10000, "pay_bm": 0.5}, dict(m.EE_REF, li_rec=True)),
             "HP + Li2CO3, 10,000 t/yr, payable 50%": ({"M_bm": 10000, "pay_bm": 0.5}, dict(m.HP, li_rec=True))}
    out = {}
    for name, (over, d) in cases.items():
        o = ev(over, d); f = o["npv_fn"]
        v = np.array([f(None, dict(ni=M["ni"][i], co=M["co"][i], li=M["li"][i], el=M["el"][i], avail=av[i])) for i in range(npaths)])
        out[name] = dict(p_npv_pos=float(np.mean(v > 0)), p5=float(np.percentile(v, 5)), p50=float(np.percentile(v, 50)), p95=float(np.percentile(v, 95)), mean=float(v.mean()), sd=float(v.std()),
                         deterministic=o["npv"], hist=np.histogram(v, bins=60)[0].tolist(), edges=np.histogram(v, bins=60)[1].tolist())
    return out
R["stochastic"] = stochastic()
print("stochastic", round(time.time() - t0)); sys.stdout.flush()
R["mc_plot"] = {d: {k: Y[d][k][:3000].tolist() for k in ("lcc", "gwp", "npv")} for d in Y}
json.dump(R, open(os.path.join(variant.RES, "unc.json"), "w"), default=float)
for d in Y: print(f"  {d:<44} LCC {R['mc_summary'][d]['lcc']['p50']:.2f} ({R['mc_summary'][d]['lcc']['p5']:.2f}-{R['mc_summary'][d]['lcc']['p95']:.2f})  GWP {R['mc_summary'][d]['gwp']['p50']:.2f}  P(LCC<HP) {R['risk'][d]['p_lcc_lt_hp']:.3f}  P(GWP<HP) {R['risk'][d]['p_gwp_lt_hp']:.3f}")

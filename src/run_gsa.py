"""Sobol' variance decomposition of the reference cell (Saltelli first-order and Jansen total-order estimators).

Usage: python src/run_gsa.py [N]     (N = 2048 by default; scrambled Sobol' sequence, seed 7; version of the analysis from EE_VARIANT)
The 25 parameters are the most influential of the Morris screen of the submitted analysis (Supplementary Data S1,
sheet 21_GSA), in the order tabulated there. Composition is held at the mean feed."""
import json, os, sys, numpy as np
from scipy import stats
from scipy.stats import qmc
ROOT = os.environ.get("EE_HOME", os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, os.path.join(ROOT, "src"))
import model as m
REG = {r["key"]: r for r in json.load(open(os.path.join(ROOT, "data", "registry_distributions.json")))}
SEL = json.load(open(os.path.join(ROOT, "data", "gsa_parameters.json")))
def ppf(r, u):
    a, b, c = r["low"], r["high"], r["base"]
    if b <= a: return c
    if r["dist"] == "uni": return a + u * (b - a)
    if r["dist"] == "logtri":
        la, lb, lc = np.log(a), np.log(b), np.log(min(max(c, a), b)); return float(np.exp(stats.triang.ppf(u, (lc - la) / (lb - la), loc=la, scale=lb - la)))
    c = min(max(c, a), b); return float(stats.triang.ppf(u, (c - a) / (b - a), loc=a, scale=b - a))
def sobol(extra, n=2048, seed=7, nboot=200):
    k = len(SEL); base = qmc.Sobol(d=2 * k, scramble=True, seed=seed).random(n); A, B = base[:, :k], base[:, k:]
    def f(U):
        out = np.empty((len(U), 2))
        for i, u in enumerate(U):
            p = dict(extra); p.update({key: ppf(REG[key], min(max(u[j], 1e-9), 1 - 1e-9)) for j, key in enumerate(SEL)})
            o = m.run(p, m.EE_REF); out[i] = (o["lcc"], o["gwp"])
        return out
    fA, fB = f(A), f(B); var = np.var(np.vstack([fA, fB]), axis=0); rng = np.random.default_rng(20261019)
    S1 = np.zeros((k, 2)); ST = np.zeros((k, 2)); lo = np.zeros((k, 2)); hi = np.zeros((k, 2))
    for j in range(k):
        AB = A.copy(); AB[:, j] = B[:, j]; fAB = f(AB)
        S1[j] = np.mean(fB * (fAB - fA), axis=0) / var; ST[j] = 0.5 * np.mean((fA - fAB) ** 2, axis=0) / var
        bs = []
        for _ in range(nboot):
            ii = rng.integers(0, n, n); v = np.var(np.vstack([fA[ii], fB[ii]]), axis=0); bs.append(0.5 * np.mean((fA[ii] - fAB[ii]) ** 2, axis=0) / v)
        lo[j], hi[j] = np.percentile(bs, 2.5, axis=0), np.percentile(bs, 97.5, axis=0)
    return dict(keys=SEL, S1=S1.tolist(), ST=ST.tolist(), ST_lo=lo.tolist(), ST_hi=hi.tolist(), n=n, runs=n * (k + 2), mean=np.vstack([fA, fB]).mean(0).tolist())
if __name__ == "__main__":
    import variant
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2048; R = sobol(dict(variant.BASE), n); mode = variant.NAME
    json.dump(R, open(os.path.join(variant.RES, "sobol.json"), "w"), indent=1)
    S1, ST = np.array(R["S1"]), np.array(R["ST"])
    print(f"{mode}: N = {n}, {len(SEL)} parameters, {R['runs']} runs")
    print(f"  sum S1: LCC {S1[:,0].sum():.6f}, GWP {S1[:,1].sum():.6f}   sum ST: LCC {ST[:,0].sum():.6f}, GWP {ST[:,1].sum():.6f}")
    for j in np.argsort(-ST[:, 0])[:5]: print(f"   LCC  {SEL[j]:<12} S1 {S1[j,0]:.4f}  ST {ST[j,0]:.4f}")
    for j in np.argsort(-ST[:, 1])[:5]: print(f"   GWP  {SEL[j]:<12} S1 {S1[j,1]:.4f}  ST {ST[j,1]:.4f}")

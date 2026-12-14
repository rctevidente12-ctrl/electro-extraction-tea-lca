"""Morris, Sobol' (independent inputs), grouped Sobol' and Shapley effects (correlated inputs, Gaussian copula)
on the paired differences dLCC and dGWP (reference cell minus HP). Writes .cache/rev/gsa_delta.json"""
import os, sys, json, time, itertools, numpy as np
from scipy import stats
from scipy.stats import qmc
sys.path.insert(0, os.path.join(os.environ['CS_WORKDIR'], '.cache', 'rev'))
from h import *
t0 = time.time(); OUT = {}
KEYS = S.KEYS; K = len(KEYS)
def ppf(k, u): return float(S.ppf(REG[k], min(max(u, 1e-9), 1 - 1e-9)))
def delta(p):
    e = ev(p, m.EE_REF); h = ev(p, m.HP); return e['lcc'] - h['lcc'], e['gwp'] - h['gwp']
# ---- Morris on the differences (r = 30, 4 levels), all 100 sampled parameters
def morris(r=30, levels=4, seed=20261020):
    rng = np.random.default_rng(seed); dlt = levels / (2 * (levels - 1)); EE = np.zeros((r, K, 2))
    f = lambda u: np.array(delta({k: ppf(k, u[j]) for j, k in enumerate(KEYS)}))
    for t in range(r):
        x = rng.integers(0, levels - 1, K) / (levels - 1); x = np.where(x + dlt > 1, x - dlt, x); y0 = f(x)
        for j in rng.permutation(K):
            x2 = x.copy(); x2[j] += dlt; y1 = f(x2); EE[t, j] = (y1 - y0) / dlt; x, y0 = x2, y1
    return np.abs(EE).mean(0), EE.std(0)
mu, sg = morris(); OUT['morris'] = dict(keys=KEYS, mu_star=mu.tolist(), sigma=sg.tolist())
print('morris', round(time.time() - t0)); sys.stdout.flush()
# ---- selection: 25 leading parameters by Morris mu* (union of the two outputs, ranked by normalised mu*)
score = np.maximum(mu[:, 0] / mu[:, 0].max(), mu[:, 1] / mu[:, 1].max()); SEL = [KEYS[j] for j in np.argsort(-score)[:25]]
OUT['sel'] = SEL; k = len(SEL)
base_u = {}  # other parameters at registry base values (as in the manuscript's Sobol analysis)
# ---- Sobol (Saltelli S1, Jansen ST), independent inputs, N = 2048
def sobol(n=2048, seed=7, nboot=200, groups=None):
    G = groups or [[j] for j in range(k)]; g = len(G)
    base = qmc.Sobol(d=2 * k, scramble=True, seed=seed).random(n); A, Bm = base[:, :k], base[:, k:]
    def f(U): return np.array([delta({key: ppf(key, u[j]) for j, key in enumerate(SEL)}) for u in U])
    fA, fB = f(A), f(Bm); var = np.var(np.vstack([fA, fB]), axis=0); rng = np.random.default_rng(20261019)
    S1 = np.zeros((g, 2)); ST = np.zeros((g, 2)); lo = np.zeros((g, 2)); hi = np.zeros((g, 2))
    for i, cols in enumerate(G):
        AB = A.copy(); AB[:, cols] = Bm[:, cols]; fAB = f(AB)
        S1[i] = np.mean(fB * (fAB - fA), axis=0) / var; ST[i] = 0.5 * np.mean((fA - fAB) ** 2, axis=0) / var
        bs = []
        for _ in range(nboot):
            ii = rng.integers(0, n, n); v = np.var(np.vstack([fA[ii], fB[ii]]), axis=0); bs.append(0.5 * np.mean((fA[ii] - fAB[ii]) ** 2, axis=0) / v)
        lo[i], hi[i] = np.percentile(bs, 2.5, axis=0), np.percentile(bs, 97.5, axis=0)
    return dict(S1=S1.tolist(), ST=ST.tolist(), ST_lo=lo.tolist(), ST_hi=hi.tolist(), var=var.tolist(), mean=np.vstack([fA, fB]).mean(0).tolist(), n=n, runs=n * (g + 2))
OUT['sobol'] = sobol(); print('sobol', round(time.time() - t0)); sys.stdout.flush()
# ---- correlation structure restricted to the selected parameters (Spearman -> Pearson on normal scores)
C = np.eye(k)
for a, b, rho in S.CORR:
    if a in SEL and b in SEL: i, j = SEL.index(a), SEL.index(b); C[i, j] = C[j, i] = 2 * np.sin(np.pi * rho / 6)
OUT['corr_pairs_in_sel'] = [(a, b, rho) for a, b, rho in S.CORR if a in SEL and b in SEL]
# groups: connected components of the correlation graph
par = list(range(k))
def fnd(i):
    while par[i] != i: i = par[i]
    return i
for i in range(k):
    for j in range(k):
        if i != j and C[i, j] != 0: par[fnd(i)] = fnd(j)
comp = {}
for i in range(k): comp.setdefault(fnd(i), []).append(i)
GR = list(comp.values()); OUT['groups'] = [[SEL[i] for i in g] for g in GR]
OUT['sobol_grouped'] = sobol(groups=GR); print('grouped sobol', round(time.time() - t0)); sys.stdout.flush()
# ---- Shapley effects under the correlated (Gaussian copula) input distribution: Song, Nelson & Staum (2016), random permutations
def shapley(m_perm=600, No=1, Ni=3, Nv=10000, seed=11):
    rng = np.random.default_rng(seed); Lc = np.linalg.cholesky(C)
    def to_par(z): u = stats.norm.cdf(z); return {key: ppf(key, u[j]) for j, key in enumerate(SEL)}
    Zv = rng.standard_normal((Nv, k)) @ Lc.T; Yv = np.array([delta(to_par(z)) for z in Zv]); V = Yv.var(0)
    Sh = np.zeros((k, 2))
    def cond(z, given, free, n):
        # sample z[free] | z[given] from the multivariate normal with covariance C
        if len(given) == 0: return rng.standard_normal((n, len(free))) @ np.linalg.cholesky(C[np.ix_(free, free)]).T
        S11 = C[np.ix_(free, free)]; S12 = C[np.ix_(free, given)]; S22 = C[np.ix_(given, given)]
        Wm = S12 @ np.linalg.inv(S22); mu_c = Wm @ z[given]; Sc = S11 - Wm @ S12.T + 1e-12 * np.eye(len(free))
        return mu_c + rng.standard_normal((n, len(free))) @ np.linalg.cholesky(Sc).T
    for _ in range(m_perm):
        pi = rng.permutation(k); prev = np.zeros(2)
        for o in range(No):
            z0 = rng.standard_normal(k) @ Lc.T
            for jj in range(k):
                if jj == k - 1: cost = V
                else:
                    Sj = list(pi[:jj + 1]); Sjc = list(pi[jj + 1:])
                    # E_{X_-S}[ Var(Y | X_-S) ]: fix X_{-S} (complement), vary X_S conditionally
                    zf = cond(z0, Sjc, Sj, Ni); ys = []
                    for zz in zf:
                        z = z0.copy(); z[Sj] = zz; ys.append(delta(to_par(z)))
                    cost = np.var(np.array(ys), axis=0, ddof=1)
                Sh[pi[jj]] += (cost - prev); prev = cost
    Sh = Sh / m_perm / V
    return dict(Sh=Sh.tolist(), V=V.tolist(), m=m_perm, Ni=Ni, No=No, Nv=Nv)
OUT['shapley'] = shapley(); print('shapley', round(time.time() - t0)); sys.stdout.flush()
json.dump(OUT, open(os.path.join(W, '.cache', 'rev', 'gsa_delta.json'), 'w'))
print('done', round(time.time() - t0))

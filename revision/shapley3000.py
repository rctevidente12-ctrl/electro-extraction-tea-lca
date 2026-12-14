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
import json as _j
OUT=_j.load(open(os.path.join(W,'.cache','rev','gsa_delta.json')))
SEL=OUT['sel']; k=len(SEL)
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
R=shapley(m_perm=3000, Ni=3, seed=12)
OUT['shapley_m3000']=R
_j.dump(OUT, open(os.path.join(W,'.cache','rev','gsa_delta.json'),'w'))
print('done', round(time.time()-t0))

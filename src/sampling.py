"""Sampling of the uncertain registry parameters: Latin hypercube, Iman-Conover rank correlations, Dirichlet feed mix."""
import json, os, numpy as np
from scipy import stats
from scipy.stats import qmc
import variant
REG = json.load(open(os.path.join(variant.ROOT, "data", "registry_distributions.json"))); RK = {r["key"]: r for r in REG}
COMP = ("w_Ni", "w_Co", "w_Mn", "w_Li", "w_Cu", "w_Al", "w_Fe")
# sampled: every parameter with a distribution, except feed composition (Dirichlet mix below) and the thermodynamic constants
KEYS = [r["key"] for r in REG if r["dist"] != "fixed" and r["key"] not in COMP and not r["key"].startswith("logK")]
if not variant.SAMPLE_PH: KEYS = [k for k in KEYS if k != "pH_cath"]
K = len(KEYS)
# target Spearman rank correlations (14 pairs)
CORR = [("tau_alk", "tau_neu", 0.6), ("kappa_c", "kappa_a", 0.5), ("perm_scale", "perm_porous", 0.5), ("life_scale_c", "life_scale_a", 0.3),
        ("k_mem_cost", "k_cat_cost", 0.3), ("P_Ru", "P_Ir", 0.5), ("P_Ru", "P_Pt", 0.4), ("c_frame_m2", "C_ref", 0.5), ("c_frame_m2", "f_ee_inst", 0.4),
        ("C_ref", "f_ee_inst", 0.4), ("p_el", "p_naoh", 0.5), ("p_el", "p_ng", 0.4), ("P_Ni", "P_Co", 0.5), ("pay_Ni", "pay_Co", 0.3)]
# seven published NMC black masses, wt% (Ni, Co, Mn, Li, Cu, Al, Fe); missing values filled with the mean of the reported values
FEEDS = np.array([[6.43, 1.78, 15.95, 2.53, 8.08, 4.79, 0.57], [16.29, 5.19, 4.78, 3.25, np.nan, np.nan, np.nan], [9.43, 8.64, 5.16, 2.15, np.nan, np.nan, np.nan],
                  [22.9, 2.98, 0.13, 2.04, np.nan, np.nan, np.nan], [15.8, 8.7, 8.4, 4.1, 2.3, 2.4, 0.1], [8.8, 10, 7.9, 3.3, 7.5, 3.5, 0.1], [8.2, 10.5, 7.5, 3.4, 7.8, 3.5, np.nan]])
FEEDS = np.where(np.isnan(FEEDS), np.nanmean(FEEDS, axis=0), FEEDS) / 100.0
def ppf(r, u):
    a, b, c = r["low"], r["high"], r["base"]; u = np.asarray(u, float)
    if b <= a: return np.full_like(u, c)
    if r["dist"] == "uni": return a + u * (b - a)
    c = min(max(c, a), b)
    if r["dist"] == "logtri":
        la, lb, lc = np.log(a), np.log(b), np.log(c); return np.exp(stats.triang.ppf(u, (lc - la) / (lb - la), loc=la, scale=lb - la))
    return stats.triang.ppf(u, (c - a) / (b - a), loc=a, scale=b - a)
def iman_conover(U, C, rng):
    n, k = U.shape
    S = stats.norm.ppf((np.argsort(np.argsort(rng.random((n, k)), axis=0), axis=0) + 0.5) / n)
    T = np.linalg.cholesky(C); Q = np.linalg.cholesky(np.corrcoef(S, rowvar=False)); Sstar = S @ np.linalg.inv(Q).T @ T.T
    out = np.empty_like(U)
    for j in range(k): out[np.argsort(Sstar[:, j]), j] = np.sort(U[:, j])
    return out
def sample(n, seed=20261019, correlated=True, feed=True):
    """Returns a list of n parameter dicts (overrides of the registry base values)."""
    rng = np.random.default_rng(seed); U = qmc.LatinHypercube(d=K, seed=rng).random(n)
    if correlated:
        C = np.eye(K)
        for a, b, rho in CORR:
            i, j = KEYS.index(a), KEYS.index(b); C[i, j] = C[j, i] = 2 * np.sin(np.pi * rho / 6)       # Spearman -> Pearson
        w, v = np.linalg.eigh(C); C = v @ np.diag(np.maximum(w, 1e-6)) @ v.T; dd = np.sqrt(np.diag(C)); C = C / np.outer(dd, dd)
        U = iman_conover(U, C, rng)
    X = np.column_stack([ppf(RK[k], U[:, j]) for j, k in enumerate(KEYS)])
    W = rng.dirichlet(np.ones(len(FEEDS)), n) @ FEEDS if feed else None
    out = []
    for i in range(n):
        p = dict(zip(KEYS, map(float, X[i])))
        if feed: p.update(zip(COMP, map(float, W[i])))
        out.append(p)
    return out

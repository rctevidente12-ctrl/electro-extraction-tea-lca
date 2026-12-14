"""Helpers for the revision analyses (reviewer round, Dec 2026). Loads the ph95 engine."""
import os, sys, json, numpy as np
W = os.environ['CS_WORKDIR']; repo = W + '/.cache/ee_repo'
os.environ['EE_HOME'] = repo; os.environ['EE_VARIANT'] = 'ph95'
if repo + '/src' not in sys.path: sys.path.insert(0, repo + '/src')
import variant, model as m, lca, sampling as S
B = dict(variant.BASE)
REG = {r['key']: r for r in S.REG}
def ev(over=None, d=None):
    p = dict(B); p.update(over or {}); return m.run(p, d)
def pair(over_list, d_ee=m.EE_REF, extra_ee=None, extra_hp=None):
    n = len(over_list); L = np.empty((n, 2)); G = np.empty((n, 2))
    for i, x in enumerate(over_list):
        e = ev(dict(x, **(extra_ee or {})), d_ee); h = ev(dict(x, **(extra_hp or {})), m.HP)
        L[i] = (e['lcc'], h['lcc']); G[i] = (e['gwp'], h['gwp'])
    return L, G
def probs(L, G):
    dL = L[:, 0] - L[:, 1]; dG = G[:, 0] - G[:, 1]
    return dict(cheaper=float((dL < 0).mean()), lower_gwp=float((dG < 0).mean()), both=float(((dL < 0) & (dG < 0)).mean()))
def q(v): return [float(np.percentile(v, 5)), float(np.median(v)), float(np.percentile(v, 95))]

"""Unit impact scores of the background flows (ecoinvent 3.12 cut-off; 183 indicators, GWP100 of IPCC 2021 last).

full     engine/unit_scores_flows.npy is present (built from a licensed ecoinvent copy by engine/export_scores.py): all indicators.
compact  default in this repository: only the GWP100 unit scores listed in data/registry.json are available; the other
         182 indicators are returned as NaN, because their unit scores cannot be redistributed under the ecoinvent licence."""
import json, os, numpy as np
ROOT = os.environ.get("EE_HOME", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
_D = json.load(open(os.path.join(ROOT, "data", "registry.json")))
KEYS = [a["key"] for a in _D["ACTIVITIES"]]; IDX = {k: j for j, k in enumerate(KEYS)}
CATS = [tuple(c) for c in _D["INDICATORS"]]; NC = len(CATS); GWP = NC - 1
_f = os.path.join(ROOT, "engine", "unit_scores_flows.npy")
MODE = os.environ.get("EE_LCA_MODE") or ("full" if os.path.exists(_f) else "compact")
if MODE == "full": U = np.load(_f)
else:
    U = np.full((NC, len(KEYS)), np.nan); U[GWP, :] = [a["gwp100"] for a in _D["ACTIVITIES"]]
def u(key): return U[:, IDX[key]]
def cat(method, name):
    for k, c in enumerate(CATS):
        if c[0] == method and name in c[1]: return k
    raise KeyError((method, name))

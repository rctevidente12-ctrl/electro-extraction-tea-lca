"""Build engine/unit_scores_flows.npy (183 indicators x background flows) from the licensed ecoinvent 3.12 unit scores.

Needs the unit-score matrix of the full ecoinvent 3.12 cut-off system and its activity list, as built by the engine scripts of
https://github.com/rctevidente12-ctrl/ph-grid-lcsa (engine/build_matrix.py, lcia.py, solve.py). Usage:
    python engine_tools/export_scores.py <folder with ei312_matrices.pkl, cf_312.pkl and unit_scores_a.npz / unit_scores_b.npz>
The activities are matched by name, location and reference product (data/registry.json, list ACTIVITIES)."""
import json, os, pickle, sys, numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); E = sys.argv[1]
meta = pickle.load(open(os.path.join(E, "ei312_matrices.pkl"), "rb"))["meta"]
U = np.vstack([np.load(os.path.join(E, f"unit_scores_{p}.npz"))["U"] for p in "ab"])
idx = {(a["activity"], a["location"], a["product"]): a["col"] for a in meta}
acts = json.load(open(os.path.join(ROOT, "data", "registry.json")))["ACTIVITIES"]
out = np.column_stack([U[:, idx[(a["activity"], a["location"], a["product"])]] * a["sign"] for a in acts])
assert np.allclose(out[-1], [a["gwp100"] for a in acts], rtol=1e-9), "GWP unit scores differ from data/registry.json"
os.makedirs(os.path.join(ROOT, "engine"), exist_ok=True); np.save(os.path.join(ROOT, "engine", "unit_scores_flows.npy"), out); print(out.shape, "written")

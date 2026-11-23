"""Surrogates of the reference cell on 18 material and process descriptors: 16,000 engine runs (Latin hypercube, seed 11), 20% hold-out.
Usage: python src/run_ml.py [N]"""
import json, os, sys, time, warnings, numpy as np
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import variant, model as m, generic as g
from scipy.stats import qmc
from sklearn.model_selection import train_test_split, KFold
from sklearn.preprocessing import StandardScaler, PolynomialFeatures
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import Ridge
from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor
from sklearn.neural_network import MLPRegressor
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, WhiteKernel, ConstantKernel
from sklearn.metrics import r2_score
N = int(sys.argv[1]) if len(sys.argv) > 1 else 16000; t0 = time.time(); OUT = ("lcc", "gwp", "SEC", "tci"); LOG = dict(lcc=True, gwp=False, SEC=True, tci=True)
def engine(X): return np.array([g.run(x) for x in X])
X = g.LOW + qmc.LatinHypercube(d=18, seed=11).random(N) * (g.HIGH - g.LOW); Y = engine(X)
ok = (Y[:, 0] > 0) & (Y[:, 0] < 60) & (Y[:, 1] > 0); X, Y = X[ok], Y[ok]
Xtr, Xte, Ytr, Yte = train_test_split(X, Y, test_size=0.2, random_state=11)
def mape(y, p): return float(np.mean(np.abs(p / y - 1)))
def mlp(): return make_pipeline(StandardScaler(), MLPRegressor(hidden_layer_sizes=(64, 64), activation="tanh", max_iter=2000, early_stopping=True, random_state=11))
MODELS = {"Quadratic ridge": lambda: make_pipeline(StandardScaler(), PolynomialFeatures(2), Ridge(alpha=1.0)),
          "Random forest": lambda: RandomForestRegressor(n_estimators=200, random_state=11, n_jobs=1),
          "Gradient boosting": lambda: GradientBoostingRegressor(n_estimators=400, max_depth=4, learning_rate=0.08, random_state=11),
          "MLP 64-64": mlp,
          "Gaussian process": lambda: make_pipeline(StandardScaler(), GaussianProcessRegressor(ConstantKernel(1.0) * RBF(np.ones(18)) + WhiteKernel(1e-4), normalize_y=True, random_state=11))}
def fit_predict(make, k, Xa, ya, Xb):
    t = np.log(ya) if LOG[k] else ya; mdl = make().fit(Xa, t); p = mdl.predict(Xb); return (np.exp(p) if LOG[k] else p), mdl
R = dict(variant=variant.NAME, n=int(len(X)), features=g.FEAT, metrics=[], parity={}); FINAL = {}
for name, make in MODELS.items():
    for j, k in enumerate(OUT):
        Xa, ya = (Xtr[:1200], Ytr[:1200, j]) if name == "Gaussian process" else (Xtr, Ytr[:, j])
        p, mdl = fit_predict(make, k, Xa, ya, Xte); R["metrics"].append(dict(test=k, model=name, r2=float(r2_score(Yte[:, j], p)), mape=mape(Yte[:, j], p)))
        if name == "MLP 64-64": FINAL[k] = mdl; R["parity"][k] = dict(engine=Yte[:1500, j].tolist(), mlp=p[:1500].tolist())
    print(name, [round(x["r2"], 4) for x in R["metrics"][-4:]], round(time.time() - t0)); sys.stdout.flush()
for j, k in enumerate(OUT):                                              # five-fold cross-validation of the MLP
    for f, (a, b) in enumerate(KFold(5, shuffle=True, random_state=11).split(X)):
        p, _ = fit_predict(mlp, k, X[a], Y[a, j], X[b]); R["metrics"].append(dict(test="cv " + k, model=f"MLP 64-64 fold {f + 1}", r2=float(r2_score(Y[b, j], p)), mape=mape(Y[b, j], p)))
# learning curve of the MLP (cost)
R["learning"] = []
for n in (250, 500, 1000, 2000, 4000, 8000, len(Xtr)):
    p, _ = fit_predict(mlp, "lcc", Xtr[:n], Ytr[:n, 0], Xte); R["learning"].append(dict(n=int(n), r2=float(r2_score(Yte[:, 0], p)), mape=mape(Yte[:, 0], p)))
# extrapolation: trained only on cathodes with an overpotential below 200 mV, tested on cathodes above 300 mV
tr = X[:, 0] < 200; te = X[:, 0] > 300
for j, k in enumerate(OUT[:2]):
    p, _ = fit_predict(mlp, k, X[tr], Y[tr, j], X[te]); R["metrics"].append(dict(test="extrapolation " + k, model="MLP 64-64", r2=float(r2_score(Y[te, j], p)), mape=mape(Y[te, j], p)))
def pred(k, Xq): p = FINAL[k].predict(Xq); return np.exp(p) if LOG[k] else p
# library stacks: 7 cathodes x 2 Ti-based anodes x 4 anion-exchange membranes stable at the anolyte pH (56 stacks), entered through their descriptors
lib_x, lib_y = [], []
for c in [k for k in m.CAT if k != "_gen"]:
    for a in ("MMO", "RuO2Cl"):
        for me in ("HWK9", "CLF50", "CLF25", "FAA3"):
            C, A, Mm = m.CAT[c], m.AN[a], m.MEM[me]; tau = m.P0["tau_neu"] if C["lab_ph"] == 1 else m.P0["tau_alk"]; e10 = m.P0["eta10_NiMoN"] if c == "NiMoN" else C["eta10"]
            lib_x.append([e10 * tau, C["b"] * tau, np.log10(C["life_h"]), C["cost_m2"], A["eta10"] * m.P0["tau_a"], A["b"] * m.P0["tau_a"], np.log10(A["life_h"]), 10.0, Mm["asr_salt"], Mm["perm"],
                          np.log10(Mm["life_h"]), Mm["cost_m2"], 50.0, 2.5, 0.3, 0.095, 1.0, np.log10(3000)])
lib_x = np.array(lib_x); lib_y = engine(lib_x)[:, :2]
for j, k in enumerate(OUT[:2]):
    err = np.abs(pred(k, lib_x) / lib_y[:, j] - 1); R["metrics"].append(dict(test="library stacks " + k, model="MLP 64-64", r2=None, mape=float(err.mean()), max_ape=float(err.max())))
R["n_library"] = len(lib_x)
# weights of the final MLP (for the calculator)
R["mlp"] = {k: dict(mean=FINAL[k][0].mean_.tolist(), scale=FINAL[k][0].scale_.tolist(), coefs=[w.tolist() for w in FINAL[k][1].coefs_], intercepts=[b.tolist() for b in FINAL[k][1].intercepts_], log=LOG[k]) for k in OUT}
json.dump(R, open(os.path.join(variant.RES, "ml.json"), "w"), default=float)
for x in R["metrics"]:
    if not x["test"].startswith("cv"): print(f"  {x['test']:<24} {x['model']:<18} R2 {x['r2'] if x['r2'] is None else round(x['r2'], 4)}  MAPE {x['mape']:.4f}")

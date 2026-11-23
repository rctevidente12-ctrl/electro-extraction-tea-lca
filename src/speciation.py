"""Equilibrium fraction of Ni, Co and Mn precipitated as M(OH)2 at a given catholyte pH.

The fractions are interpolated from the speciation curve of the study (mid solubility data set, reference
leachate: Davies activity coefficients, 1:1 sulfate complexes, hydroxide solubility products), tabulated at
0.05 pH steps in Supplementary Data S1, sheet F03_speciation, and copied to data/speciation_reference_curve.json.
The curve is for the reference leachate composition; it does not change with feed composition or free acid."""
import json, os, bisect
ROOT = os.environ.get("EE_HOME", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
_C = json.load(open(os.path.join(ROOT, "data", "speciation_reference_curve.json")))
_PH = _C["pH"]
def _interp(y, ph):
    if ph <= _PH[0]: return y[0]
    if ph >= _PH[-1]: return y[-1]
    i = bisect.bisect_right(_PH, ph) - 1; t = (ph - _PH[i]) / (_PH[i + 1] - _PH[i])
    return y[i] + t * (y[i + 1] - y[i])
def fraction_precipitated(p, ph):
    return {k: min(max(_interp(_C["frac." + k], ph), 0.0), 1.0) for k in ("Ni", "Co", "Mn")}

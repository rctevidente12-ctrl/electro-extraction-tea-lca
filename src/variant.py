"""Three versions of the analysis, selected with the environment variable EE_VARIANT.

ph95       (default; results of the revised manuscript) precipitation yield of Ni, Co and Mn coupled to the catholyte pH
           through the speciation curve; catholyte pH is a design variable constrained to 9.1 or above, 9.5 in the reference case.
ph91fixed  precipitation yield fixed (0.97, sampled 0.92-0.995) and catholyte pH constrained to 9.1 or above (9.1 in the reference case).
submitted  the submitted version: fixed yield, catholyte pH 8.5 (sampled 7.5-9.5). Kept to list the differences."""
import os
NAME = os.environ.get("EE_VARIANT", "ph95")
if NAME == "ph95":        BASE = dict(yield_mode="ph", pH_cath=9.5); SAMPLE_PH = False; PH_RANGE = (9.1, 9.5)
elif NAME == "ph91fixed": BASE = dict(pH_cath=9.1);                  SAMPLE_PH = False; PH_RANGE = (9.1, 9.5)
elif NAME == "submitted": BASE = dict();                             SAMPLE_PH = True;  PH_RANGE = (7.8, 9.5)
else: raise SystemExit("EE_VARIANT must be ph95, ph91fixed or submitted")
# S22 of the submitted version set the catholyte to pH 9.5, which is now the reference case; with the coupled yield it shows the lower limit of the constraint instead
SCENARIO_PATCH = {"S22": dict(name="Catholyte pH 9.1 (lower limit of the constraint; Mn stays in solution)", overrides={"pH_cath": 9.1})} if NAME == "ph95" else {}
ROOT = os.environ.get("EE_HOME", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "results", NAME); os.makedirs(RES, exist_ok=True)

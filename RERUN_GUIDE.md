# Independent re-run of the key results (SSI 117760, reviewer request M12)

For a person who did not write the code. Takes about 30 minutes, most of it waiting.

## 1. Get the code
Download the archive from Zenodo (DOI in the manuscript's Data Availability Statement) or clone
https://github.com/rctevidente12-ctrl/electro-extraction-tea-lca, then open a terminal in the folder.

## 2. Install (Python 3.11 or later)
```
pip install -r requirements.txt
```
No ecoinvent licence is needed: cost and climate results run in "compact" mode.

## 3. Run the checks and note the numbers

| Command | What to check | Expected |
|---|---|---|
| `python tests/test_reference.py` | last line | `ALL CHECKS PASSED` |
| `python tests/test_balances.py` | last line | `ALL TESTS PASSED` (18 tests) |
| `python src/run_core.py` | first printed line | HP 8.86 USD/kg, 5.03 kg CO2e/kg; EE reference 8.06, 4.66; 609 feasible of 882; 2-D front 19 points |
| `python src/run_unc.py 10000 2048` (about 15–30 min) | printed lines for "S02 EE reference" | P(LCC<HP) 0.750, P(GWP<HP) 0.660 |

Commands 1–3 take under a minute. Command 4 is the Monte Carlo behind the 75% / 66% / 53% probabilities.

## 4. Report back
Send Ralph: your name and affiliation, the date, your Python version, and a screenshot or copy of the last lines
of each command. Any number that differs from the table above, even slightly, is useful to report.

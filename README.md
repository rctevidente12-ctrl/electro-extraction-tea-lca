# Electrogenerated base versus caustic soda for battery black mass: TEA-LCA model

Model code and results for the manuscript

> Evidente, R. C., & Almendrala, M. *Electrogenerated base versus caustic soda for recovering nickel, cobalt and manganese from battery black mass: coupled techno-economic and life cycle assessment with Pareto-based materials selection under uncertainty.* Submitted to *Sustainable Science and Innovation* (manuscript 117760).

The code compares two ways of supplying base for mixed hydroxide precipitation (MHP) from the leachate of NMC black mass: a membrane-divided electro-extraction cell (EE) and purchased sodium hydroxide (HP). One process model feeds a cost model and a life cycle model, and every analysis in the manuscript calls it.

## What is in the repository

| Path | Content |
|---|---|
| `src/model.py` | Process, cell, cost and life cycle engine (mass and charge balance, cell voltage, stack cost, discounted cash flow, inventory) |
| `src/speciation.py` | Fraction of Ni, Co and Mn precipitated at a given catholyte pH (stored curve of manuscript Figure 2) |
| `src/variant.py` | The three versions of the analysis (see below) |
| `src/lca.py` | Unit scores: all 183 indicators (full mode) or GWP100 only (compact mode) |
| `src/sampling.py` | Latin hypercube, Iman-Conover rank correlations, Dirichlet feed mix |
| `src/run_core.py` | Base designs, 87 scenarios, 882-design enumeration and Pareto fronts, one-at-a-time sensitivity, break-even roots, pH sweep |
| `src/run_unc.py` | Monte Carlo, Spearman and partial rank correlations, Morris, Sobol', rank stability, stochastic cash flows |
| `src/run_gsa.py` | Sobol' indices only (prints the unrounded sums) |
| `src/run_opt.py` | NSGA-II over materials, operating window and scale |
| `src/generic.py`, `src/run_ml.py` | Descriptor-based engine and surrogate models |
| `src/report_numbers.py` | Every number quoted in the text and tables of the manuscript |
| `src/figs.py` | Figures 3-17 and the graphical abstract |
| `src/export_tables.py` | Result sheets of Supplementary Data S1 |
| `data/` | Parameter registry (124 inputs), distributions, scenarios, materials library, GWP100 unit scores, speciation curve, stored results of the submitted version |
| `results/` | Results of the three versions as JSON (`core`, `unc`, `opt`, `ml`, `numbers`) |
| `figs/ph95/` | Figures of the revised manuscript |
| `tests/test_reference.py` | The engine against stored results of the submitted version |
| `tests/test_balances.py` | Unit tests of the Faraday, mass, energy and cash-flow balances (version 1.1.0) |
| `revision/` | Scripts of the analyses added in revision: paired-difference Morris, Sobol', grouped Sobol' and Shapley effects (`gsa_delta.py`, `shapley3000.py`), structural and scenario tests (`scen.py`), SIT speciation with PHREEQC (`speciation_sit.py`, needs `phreeqpython` and the ThermoChimie `sit.dat`) |
| `RERUN_GUIDE.md` | Four commands and expected numbers for an independent re-run |
| `calculator/` | Browser calculator of the submitted version (fixed yield, catholyte pH 8.5) |
| `engine_tools/export_scores.py` | How the unit scores were exported from the ecoinvent matrices |

## Running it

```bash
pip install -r requirements.txt
bash run_all.sh                      # revised manuscript (EE_VARIANT=ph95)
EE_VARIANT=ph91fixed bash run_all.sh # alternative pH treatment
EE_VARIANT=submitted bash run_all.sh # assumptions of the submitted version
```

Python 3.11 or later. The full sequence takes about one hour on two cores; `tests/test_reference.py` and `src/run_core.py` take under a minute.

### Without ecoinvent (compact mode)

Cost and climate (GWP100) results need nothing beyond this repository. `data/registry.json` holds the GWP100 unit scores of the 27 linked activities, so the levelised conversion cost, GWP100, Pareto fronts, Monte Carlo, Sobol' sums, NSGA-II and surrogates all regenerate. Compact mode is selected automatically when the folder `engine/` is absent; the other 182 indicators are then reported as not available, and Figure 5 and sheet `09_LCIA` are skipped.

### With ecoinvent (full mode)

The other indicators (ReCiPe 2016 midpoints, cumulative energy demand and the rest of the 183) need unit scores computed from a licensed copy of ecoinvent 3.12 (cut-off). ecoinvent data are not redistributed here. `engine_tools/export_scores.py` documents how the file `engine/unit_scores_flows.npy` (183 indicators x 27 activities) is built from the technosphere and biosphere matrices and the characterisation factors; the activities are listed in `data/registry.json` under `ACTIVITIES`.

## The three versions

`EE_VARIANT` selects how catholyte pH and precipitation yield are treated.

| Version | Yield of Ni, Co, Mn into MHP | Catholyte pH | Use |
|---|---|---|---|
| `ph95` (default) | 0.97 x equilibrium fraction precipitated at the catholyte pH | design variable, 9.1 to 9.5; 9.5 in the reference case | results of the revised manuscript |
| `ph91fixed` | fixed at 0.97 (sampled 0.92-0.995) | 9.1 in the reference case, 9.1 to 9.5 in the optimisation | alternative treatment reported as a sensitivity |
| `submitted` | fixed at 0.97 (sampled 0.92-0.995) | 8.5 (sampled 7.5-9.5) | assumptions of the submitted version, kept to list the differences |

Headline results, reference cell against HP, 3,000 t/yr, US-RFC grid:

| Version | LCC cell, USD/kg | GWP cell, kg CO2e/kg | LCC HP | GWP HP |
|---|---|---|---|---|
| `ph95` | 8.06 | 4.66 | 8.86 | 5.03 |
| `ph91fixed` | 7.43 | 4.37 | 8.19 | 4.75 |
| `submitted` | 7.42 | 4.34 | 8.19 | 4.75 |

## Relation to the submitted manuscript

The scripts that produced the submitted manuscript were not archived. This code was re-implemented from the equations and parameter registry of the manuscript and from the engine embedded in the browser calculator of the submitted version, and checked against the stored results of that version:

- base designs, cell voltage, current efficiency and specific energy to 1e-9;
- all 882 enumerated designs (623 feasible, 19 on the cost-climate front);
- the first 2,000 stored Monte Carlo draws, re-evaluated with their stored inputs, to 1e-9;
- 183 indicators for the four base designs, scenarios S01-S69, 216 one-at-a-time rows and the seven break-even roots.

`tests/test_reference.py` repeats the first three checks. Quantities that depend on random numbers (Monte Carlo summaries, Morris and Sobol' indices, rank stability, NSGA-II fronts, surrogate metrics) use the same methods and sample sizes with new draws, so they differ from the submitted values within sampling error. The stochastic cash-flow module and the surrogate training set were re-implemented from their description in the manuscript; their definitions are in `src/run_unc.py` and `src/run_ml.py`. The surrogate metrics agree with the submitted ones; the stochastic cash flows give a higher probability of a positive NPV with lithium recovery than the submitted version. Sheet `29_Differences` of Supplementary Data S1 lists every value side by side.

Random seeds: Monte Carlo 20261019, Morris 20261020, Sobol' 7, rank stability 20261021, stochastic cash flows 20261022, NSGA-II 42, surrogates 11.

## Version history

- 1.1.0 (December 2026): unit tests (`tests/test_balances.py`), revision analyses (`revision/`), re-run guide; the unsourced primary-metal validation point and the press-release sources of the reference plant scale were removed. No result of the engine changed.
- 1.0.0 (November 2026): first deposit.

## Licence and citation

Code: MIT licence (see `LICENSE`). Cite the Zenodo record of the release you used. The DOI badge on the GitHub page points to the archived versions.

## Contact

Ralph Carlo Evidente, Technical University of Denmark, rctev@dtu.dk

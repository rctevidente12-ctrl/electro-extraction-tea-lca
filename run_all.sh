#!/usr/bin/env bash
# Reproduces the results of the manuscript, in order. Run from the repository root.
# EE_VARIANT selects the version of the analysis: ph95 (default; revised manuscript), ph91fixed, submitted. See src/variant.py.
set -euo pipefail
export EE_HOME="$(pwd)"; export EE_VARIANT="${EE_VARIANT:-ph95}"
python tests/test_reference.py       # the engine against the submitted results (base designs, 882 designs, 2,000 Monte Carlo draws)
python tests/test_balances.py        # unit tests: Faraday, mass, energy and cash-flow balances (added in version 1.1.0)
python src/run_core.py               # base designs, 87 scenarios, enumeration and Pareto fronts, one-at-a-time, break-even, pH sweep
python src/run_unc.py 10000 2048     # Monte Carlo (seed 20261019), correlations, Morris (20261020), Sobol' (7), rank stability (20261021), stochastic cash flows (20261022)
python src/run_gsa.py                # prints the sums of the Sobol' indices quoted in Section 3.5
python src/run_opt.py                # NSGA-II (seed 42)
python src/run_ml.py 16000           # surrogates (seed 11)
python src/report_numbers.py         # every number quoted in the text and tables -> results/<variant>/numbers.json
python src/figs.py                   # Figures 3-17 and the graphical abstract (Figure 1 is a drawing; Figure 2 is the stored speciation curve)
python src/export_tables.py          # result sheets of Supplementary Data S1 -> results/<variant>/tables.xlsx

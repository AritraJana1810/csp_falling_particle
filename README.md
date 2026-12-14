# Falling-particle CSP model (ME597 project, CSP pathway)

Sizes and dispatches a falling-particle CSP plant (heliostats, tower, falling-particle
receiver, two-bin particle storage, particle-to-process heat exchanger) with natural-gas
backup to meet the ethane-cracker heat demand in the course repo, at Van Horn, TX.
It extends `gas_heat_model.py` from the course repo (same Pyomo structure and units).

## Files

| File | What it does |
|---|---|
| `params.py` | Every input, each with its source (see the report's Appendix B) |
| `weather.py` | Loads the NSRDB TMY CSV, adds sun position (pvlib / NREL SPA) |
| `field.py` | SolarPILOT (PySAM) field layout and optical-efficiency table |
| `components.py` | Receiver efficiency correlation, particle cp, storage, exchanger and tower cost models |
| `thermal.py` | Pinch analysis: which duty particles can serve, lowest particle return temperature |
| `csp_model.py` | The Pyomo LP (design + 8760-h dispatch) |
| `run.py` | `analyze()`: full pipeline for one case, with SolarPILOT/LP iteration |
| `experiments.py` | Runs every case in the report, writes `results/results.json` |
| `optimistic.py` | Combined optimistic case and its carbon-price breakeven |
| `verify.py` | Independent checks (energy balance, repo cross-checks, spot values) |
| `figures.py` | Report/slide figures into `figures/` |
| `data/` | Van Horn NSRDB TMY (from the class notebook) and the repo load file |

## Run

```bash
pip install pyomo highspy nlr-pysam pvlib pandas scipy matplotlib
python experiments.py   # ~30 min on 4 cores (37 cases)
python verify.py
python figures.py
```

Tested with Python 3.13, Pyomo 6.11.0, HiGHS (highspy), PySAM 8.0.0, pvlib 0.16.1.
To add it to the class repo, copy this folder into your CSP branch; the LP can also be
solved with CPLEX by changing `"appsi_highs"` in `csp_model.py`.

## Use of AI tools

This project was completed with assistance from Claude (Anthropic), an AI assistant.

**What the AI assisted with**
- Writing and debugging parts of the Python model code
- Drafting and editing the written report
- Building the presentation slides, figures and speaker notes

**What I did and verified myself**
- Defined the problem, modelling approach and engineering assumptions
- Ran the model and checked the results with the automated checks in `verify.py`,
  including reproducing the course gas-only model (`run_gas_heat_model.py`)
- Checked the inputs against the cited sources (González-Portillo et al. 2021;
  Mills et al. 2022; NSRDB; course repository)
- Reviewed and take responsibility for all code, results and conclusions

All numerical results come from running the code in this repository.

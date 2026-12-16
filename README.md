# Frequency-constrained unit commitment on ACTIVSg2000 with 2025 ERCOT data

Preliminary study by Pelumi Peter Aluko-Olokun (SMIEEE, MIET), Sheffield, United Kingdom.

This repository tests frequency-constrained unit commitment (FCUC) with synthetic inertia from wind on the ACTIVSg2000 synthetic Texas grid. Hourly ERCOT demand, wind and solar for three days in spring 2025 come from the U.S. EIA Hourly Electric Grid Monitor (EIA-930).

## Contents

| Path | What it is |
| --- | --- |
| `fcuc_activsg2000_ercot.ipynb` | The model and all runs, written for Google Colab |
| `fcuc_ercot.py` | The same model and runs as a Python script |
| `data/ercot_2025-*.csv` | Hourly ERCOT demand, wind and solar (MW, before scaling) for 6 March, 5 April and 7 April 2025 |
| `results/*_scenarioA_results.csv` | Results with primary reserve on synchronous units |
| `results/*_scenarioB_results.csv` | Results with only 1,400 MW of reserve on synchronous units |
| `results/*_hourly.csv` | Hour-by-hour commitment, inertia and curtailment |

## Parameters

Frequency limits follow ERCOT's published criteria: a 2,750 MW largest loss (the two South Texas Project units), critical inertia of 100 GW·s, a control-room action level of 105 GW·s and an alarm level of 120 GW·s. Inertia constants (coal 4.0 s, gas 3.5 s, nuclear 4.1 s, hydro 2.5 s) sit within ERCOT's ranges by unit type. Scenario A holds 2,750 MW of primary reserve on synchronous units at up to 10% of each rating, a calibration that keeps the model's minimum inertia near ERCOT's recorded minimum. Scenario B holds 1,400 MW at up to 20% per unit, ERCOT's figures for conventional generation.

## How to run

Colab: open the notebook, run all cells, and upload the three files in `data/` when asked. A full run takes roughly 20 to 40 minutes.

Locally: `pip install highspy numpy pandas`, then `python fcuc_ercot.py`. The script downloads the ACTIVSg2000 case from MATPOWER and writes to `results/`.

## Main results

Scenario A: the lowest inertia under conventional scheduling was 126.5 GW·s (6 March), 129.0 GW·s (5 April) and 128.3 GW·s (7 April), above all three ERCOT levels, so the inertia constraint changed nothing.

Scenario B: conventional scheduling fell to 37.7, 71.3 and 60.6 GW·s. Holding 100 GW·s with synchronous units alone added 16.8%, 4.2% and 1.6% to daily cost. Emulated inertia of 4 s from wind removed the increase on 6 March and 5 April and about half of it on 7 April, a low-wind day. The model has no minimum run times or start-up costs, so these increases are likely overstated. See the technical note for the full discussion.

## Data sources

- ACTIVSg2000: A. B. Birchfield, T. Xu, K. M. Gegner, K. S. Shetye and T. J. Overbye, "Grid structural characteristics as validation criteria for synthetic networks," IEEE Transactions on Power Systems, vol. 32, no. 4, pp. 3258-3265, 2017, doi: 10.1109/TPWRS.2016.2616385. The case file is not redistributed here; the notebook downloads it from MATPOWER.
- ERCOT hourly data: U.S. Energy Information Administration, Hourly Electric Grid Monitor (EIA-930), respondent ERCO, local time.

## Related work

A. O. Olasoji, D. T. O. Oyedokun, A. V. Adebayo, M. Rajabdorri, J. E. Sierra-Aguillar, A. Ajayi-Obey and P. P. Aluko-Olokun, "Co-optimizing synthetic and synchronous inertia in frequency-constrained unit commitment: a case study on La Palma," 2026 IEEE Texas Power and Energy Conference (TPEC), doi: 10.1109/TPEC67884.2026.11513199.

## Licence

Code is released under the MIT licence. Data and results files are released under CC BY 4.0.

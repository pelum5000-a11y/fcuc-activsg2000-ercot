"""Builds fcuc_activsg2000_ercot_v1.1.ipynb: a self-contained Colab notebook (code and data inside)."""
import json

import itertools
_ids = itertools.count(1)

def md(text):
    return {"cell_type": "markdown", "id": f"c{next(_ids):02d}", "metadata": {}, "source": text}

def code(text):
    return {"cell_type": "code", "id": f"c{next(_ids):02d}", "metadata": {}, "execution_count": None, "outputs": [], "source": text}

def writefile(name):
    return code(f"%%writefile {name}\n" + open(name).read())

data_cells = []
for d in ["2025-03-06", "2025-04-05", "2025-04-07"]:
    data_cells.append(f"open('data/ercot_{d}.csv', 'w').write('''" + open(f"data/ercot_{d}.csv").read() + "''')\n")

cells = [
    md("# Frequency-constrained unit commitment on ACTIVSg2000 with 2025 ERCOT data (v1.1)\n\n"
       "Pelumi Peter Aluko-Olokun. This notebook runs the version 1.1 study in a browser, with nothing to upload.\n\n"
       "- **Scheduling:** 24-hour unit commitment on the ACTIVSg2000 synthetic Texas grid, with hourly ERCOT demand, wind and solar (EIA-930) for 6 March, 5 April and 7 April 2025. Every hour is checked against four events: a 2,750 MW generator trip (E1), a fault in which a share of wind and solar output fails to ride through (E2), a 1,500 MW data-centre load loss (E3) and a 3,800 MW load loss (E4).\n"
       "- **Frequency response:** the first 30 seconds of system frequency after each event in each hour, with inertia, governors, load resources and load damping. One parameter, the governor lag, is calibrated so that ERCOT's critical inertia of 100 GW·s just reaches 59.3 Hz after a 2,750 MW trip.\n\n"
       "Set `QUICK = True` (the default) to run one day and five cases in about 5 to 10 minutes. Set it to `False` for all three days and ten cases per day, which takes about an hour on Colab."),
    code("!pip install -q highspy\n"
         "![ -f case_ACTIVSg2000.m ] || wget -q -O case_ACTIVSg2000.m https://raw.githubusercontent.com/MATPOWER/matpower/master/data/case_ACTIVSg2000.m\n"
         "import os; os.makedirs('data', exist_ok=True); os.makedirs('results_v1.1', exist_ok=True)"),
    md("## Model code\n\nThe next three cells write the scheduling model, the frequency response model and the charts to files. They are the same files as in the repository."),
    writefile("fcuc_ercot.py"),
    writefile("freq_response.py"),
    writefile("make_charts_frequency.py"),
    md("## ERCOT data\n\nHourly demand, wind and solar for ERCOT from the EIA-930 Hourly Electric Grid Monitor (respondent ERCO, local time), before scaling to the model."),
    code("".join(data_cells) + "print(sorted(os.listdir('data')))"),
    md("## Run the scheduling cases"),
    code("QUICK = True\n\n"
         "import importlib, pandas as pd\n"
         "import fcuc_ercot as f, freq_response as fr, make_charts_frequency as mc\n"
         "for m in (f, fr, mc): importlib.reload(m)\n\n"
         "case = f.load_case('case_ACTIVSg2000.m')\n"
         "DAYS = ['2025-04-05'] if QUICK else ['2025-03-06', '2025-04-05', '2025-04-07']\n"
         "QUICK_CASES = ['UC phi=0.1', 'FCUC load loss 1500 phi=0.0 k_em=0', 'FCUC load loss 1500 phi=0.1 k_em=4',\n"
         "               'FCUC load loss 3800 phi=0.0 k_em=0', 'FCUC load loss 3800 phi=0.0 k_em=4']\n"
         "runs = [r for r in f.runs_frequency() if (r[0] in QUICK_CASES or not QUICK)]\n"
         "for d in DAYS:\n"
         "    res, hrs = f.run_day(case, f'data/ercot_{d}.csv', 'B', runs)\n"
         "    res.to_csv(f'results_v1.1/{d}_freq_results.csv', index=False)\n"
         "    hrs.to_csv(f'results_v1.1/{d}_freq_hourly.csv')\n"
         "    display(res[['day', 'case', 'cost_k', 'gap_pct', 'min_inertia_GWs', 'spill_MWh', 'solve_s']])"),
    md("## Frequency response for every hour and event\n\n"
       "Lowest frequency after under-frequency events (E1, E2) and highest after load losses (E3, E4). "
       "Load shedding is flagged, not simulated: `hours_below_59.3` counts hours in which frequency would reach the first load-shedding stage."),
    code("h, rows, sim = mc.run_analysis('results_v1.1', DAYS)\n"
         "print(f'calibrated governor lag: {fr.P[\"gov_T\"]:.2f} s')\n"
         "summary = sim.groupby(['day', 'case', 'event']).agg(\n"
         "    lowest_Hz=('extreme_Hz', 'min'), highest_Hz=('extreme_Hz', 'max'),\n"
         "    max_initial_rocof=('rocof_initial', 'max'), hours_below_59_3=('ufls', 'sum')).round(3)\n"
         "summary"),
    md("## Charts"),
    code("mc.charts('results_v1.1', 'charts', DAYS)\n"
         "from IPython.display import Image, display\n"
         "for p in sorted(os.listdir('charts')):\n"
         "    display(Image(f'charts/{p}'))"),
    md("## Limits\n\n"
       "- The grid is one bus with one frequency: no network, no fault location and no voltage effects.\n"
       "- The frequency model has one aggregate governor, and its lag is calibrated to ERCOT's critical inertia rather than measured. Other parameters (droop, deadband, load damping, 1,400 MW of load resources) are typical values, not ERCOT data.\n"
       "- There are no minimum run times, start-up costs or ramp limits, so cost increases are likely overstated.\n"
       "- Three days are a case study, not a year of operation."),
]

nb = {"cells": cells, "metadata": {"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
                                   "language_info": {"name": "python"}, "colab": {"provenance": []}},
      "nbformat": 4, "nbformat_minor": 5}
json.dump(nb, open("fcuc_activsg2000_ercot_v1.1.ipynb", "w"), indent=1)
print("written")

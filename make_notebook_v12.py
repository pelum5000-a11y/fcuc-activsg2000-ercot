"""Builds fcuc_activsg2000_ercot_v1.2.ipynb: a self-contained Colab notebook (code and data inside)."""
import json

import itertools
_ids = itertools.count(1)

def md(text):
    return {"cell_type": "markdown", "id": f"c{next(_ids):02d}", "metadata": {}, "source": text}

def code(text):
    return {"cell_type": "code", "id": f"c{next(_ids):02d}", "metadata": {}, "execution_count": None, "outputs": [], "source": text}

def writefile(name):
    return code(f"%%writefile {name}\n" + open(name).read())

def datafile(path):
    return "open(%r, 'w').write(%r)\n" % (path, open(path).read())

cells = [
    md("# Frequency-constrained unit commitment on ACTIVSg2000 with 2025 ERCOT data (v1.2)\n\n"
       "Pelumi Peter Aluko-Olokun. This notebook runs the version 1.2 study in a browser, with nothing to upload.\n\n"
       "- **Scheduling:** 24-hour unit commitment on the ACTIVSg2000 synthetic Texas grid with hourly ERCOT demand, wind and solar (EIA-930), full fuel curves, start-up costs, minimum run times and ramps.\n"
       "- **Events:** a 2,750 MW generator trip, and a fault that loses 1,354 MW plus 10% of wind and solar output.\n"
       "- **Battery fast response:** a step at 59.85 Hz, full within 0.25 s, with none, up to 450 MW (ERCOT's cap) or as much as needed.\n"
       "- **Checks:** the frequency model against 44 measured ERCOT events and Odessa 2022, then every scheduled hour.\n\n"
       "Set `QUICK = True` (the default) to run 6 March 2025 with ten cases, about 5 to 15 minutes. Set it to `False` for all three days and 23 cases a day, which takes about an hour on Colab."),
    code("!pip install -q highspy\n![ -f case_ACTIVSg2000.m ] || wget -q -O case_ACTIVSg2000.m https://raw.githubusercontent.com/MATPOWER/matpower/master/data/case_ACTIVSg2000.m\n"
         "import os; os.makedirs('data', exist_ok=True); os.makedirs('results_v1.2', exist_ok=True)"),
    md("## Model code\n\nThe next cells write the same files as in the repository."),
    writefile("fcuc_ercot.py"), writefile("freq_response.py"), writefile("fcuc_v12.py"), writefile("freq_v12.py"), writefile("make_charts_v12.py"),
    md("## Data\n\nHourly ERCOT demand, wind and solar (EIA-930, before scaling), unit classes from RTS-GMLC, the fitted frequency rule and the measured ERCOT events."),
    code("".join(datafile("data/" + f) for f in ["ercot_2025-03-06.csv", "ercot_2025-04-05.csv", "ercot_2025-04-07.csv", "unit_classes.csv", "frequency_rule.json", "ercot_events.csv"]) + "print(sorted(os.listdir('data')))"),
    md("## Test the frequency model against measured events\n\nNothing is refitted. `error_Hz` is the modelled fall minus the measured fall."),
    code("import importlib, pandas as pd\nimport fcuc_v12 as f, freq_v12 as q, make_charts_v12 as mc\nfor m in (f, q, mc): importlib.reload(m)\npd.set_option('display.max_colwidth', None)\n\n"
         "p, S, L = q.calibrated()\nev, od, _ = q.check_events()\nev.round(4).to_csv('results_v1.2/measured_events.csv', index=False); od.round(3).to_csv('results_v1.2/odessa_2022.csv', index=False)\n"
         "print('Critical inertia with 450 MW of FFR in place of load resources: %.1f GW s (ERCOT: 88)' % q.critical_inertia(450, 950, S_on=S, L=L))\n"
         "display(ev[['time', 'loss_MW', 'drop_Hz', 'model_drop_Hz', 'error_Hz']].round(3)); display(od.round(3)); display(mc.measured_events())"),
    md("## Run the scheduling cases"),
    code("QUICK = True\n\nDAYS = ['2025-03-06'] if QUICK else ['2025-03-06', '2025-04-05', '2025-04-07']\n"
         "NAMES = [n for n in f.cases() if n.startswith('all unit costs') and '3,800' not in n and n != 'all unit costs | trip, inertia rule | k_em=4'] if QUICK else None\n"
         "for d in DAYS:\n    res, hrs = f.run(d, NAMES, threads=2)\n    display(res[['day', 'case', 'cost_k', 'extra_cost_pct', 'min_inertia_GWs', 'hours_below_100', 'ffr_max_MW', 'gap_pct']].round(2))"),
    md("## Lowest frequency for every schedule\n\nE1 is the generator trip and E2 the fault. Load shedding is not simulated: a value below 59.3 Hz means it would start."),
    code("h, out = q.check_schedules(days=DAYS)\nout[['day', 'case', 'E1_lowest_Hz', 'E2_lowest_Hz', 'E2_hours_below_59_3', 'battery_max_MW', 'governor_reserve_max_MW']].round(2)"),
    md("## Charts"),
    code("fig = mc.cost_of_fault(days=DAYS[:2]); fig2 = mc.fault_by_hour(days=DAYS)\nif not QUICK: fig3 = mc.cost_by_model(days=DAYS)\n"
         "from IPython.display import display\nfor g in [fig, fig2] + ([] if QUICK else [fig3]): display(g)"),
    md("## Limits\n\n- One bus and one frequency: no network, fault location or voltage effects.\n- Start-up costs, run times and ramps are borrowed from RTS-GMLC by unit type and size. Start-up cost is warm-start fuel only.\n"
       "- Battery energy limits and payments are not modelled.\n- On measured events the model is off by about a fifth of the fall on average, and it overstated the fall at Odessa by about 0.09 Hz.\n- Three days are a case study, not a year of operation."),
]

nb = {"cells": cells, "metadata": {"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
                                   "language_info": {"name": "python"}, "colab": {"provenance": []}},
      "nbformat": 4, "nbformat_minor": 5}
json.dump(nb, open("fcuc_activsg2000_ercot_v1.2.ipynb", "w"), indent=1)
print("written")

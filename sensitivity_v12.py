"""Version 1.2 sensitivity runs: do the results depend on the assumed start-up costs and run times?

Three variants of data/unit_classes.csv: start-up costs halved; no minimum up or down times; every gas unit given the
data of a small fast-start gas turbine. Usage: python sensitivity_v12.py   (36 runs, about 5 minutes on 4 cores)
"""
import os, sys
from multiprocessing import Pool
import pandas as pd
import fcuc_v12 as m

DAYS = ("2025-03-06", "2025-04-05", "2025-04-07")
CASES = ("all unit costs | conventional", "all unit costs | trip, inertia rule | k_em=0",
         "all unit costs | trip+fault, inertia rule | k_em=0", "all unit costs | trip+fault, frequency rule, battery up to 450 MW | k_em=0")


def classes(variant):
    uc = pd.read_csv(os.path.join(m.HERE, "data", "unit_classes.csv"), index_col=0)
    if variant == "half start-up costs": uc["start_per_MW"] *= 0.5
    if variant == "no minimum run times": uc[["min_up_h", "min_down_h"]] = 0.0
    if variant == "all gas units fast-start":
        for c in ("start_per_MW", "min_up_h", "min_down_h", "ramp_frac_h"): uc.loc["gas_CC", c] = uc.loc["gas_CT", c]
    return uc


def job(a):
    v, day, name = a; case = m.load_case(os.path.join(m.HERE, "case_ACTIVSg2000.m"))
    res, hr, _ = m.solve(case, *m.day_inputs(case, day), **m.cases()[name], gap=0.001, time_limit=600, uc=classes(v))
    return dict(variant=v, day=day, case=name, hours_below_100=int((hr.H_eff_GWs < 99.999).sum()), **res)


if __name__ == "__main__":
    jobs = [(v, d, c) for v in ("half start-up costs", "no minimum run times", "all gas units fast-start") for d in DAYS for c in CASES]
    with Pool(int(os.environ.get("WORKERS", os.cpu_count()))) as p: r = pd.DataFrame(p.map(job, jobs, chunksize=1))
    base = r[r.case == CASES[0]].set_index(["variant", "day"]).cost_k
    r["extra_cost_pct"] = [100 * (x.cost_k / base[(x.variant, x.day)] - 1) for x in r.itertuples()]
    os.makedirs("results_v1.2", exist_ok=True); r.round(3).to_csv("results_v1.2/sensitivity.csv", index=False)
    print(r[["variant", "day", "case", "status", "cost_k", "extra_cost_pct", "min_inertia_GWs", "hours_below_100", "gap_pct", "unserved_MWh"]].round(2).to_string())

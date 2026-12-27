"""Frequency-constrained unit commitment on ACTIVSg2000 with 2025 ERCOT data: version 1.2 model.

What changed from version 1.1 (fcuc_ercot.py, kept as published):
  * fuel cost uses the full quadratic curve in the case file (version 1.1 dropped the squared term);
  * start-up costs, minimum up and down times and ramp limits, from the RTS-GMLC data set;
  * the day is cyclic: hour 0 follows hour 23, so there is no assumed starting state;
  * batteries can provide fast frequency response (FFR): a step at 59.85 Hz, full in 0.25 s;
  * the fault event can be held above 59.3 Hz directly (frequency rule) instead of by scaling inertia.
Identical units are grouped, and the model schedules how many of each group are on.

Usage: python fcuc_v12.py [day ...]      (days: 2025-03-06 2025-04-05 2025-04-07; 23 cases a day, 15 to 40 minutes)
"""
import json, math, os, sys, time
import numpy as np, pandas as pd, scipy.sparse as sp, highspy
from fcuc_ercot import load_case

HERE = os.path.dirname(os.path.abspath(__file__))
H = {"coal": 4.0, "ng": 3.5, "nuclear": 4.1, "hydro": 2.5}      # s on machine rating, as in versions 1.0 and 1.1
RESERVE_FRAC, RESERVE_MW, HCRIT, DP_REF = 0.20, 1400.0, 100_000.0, 2750.0   # scenario B
LARGEST_UNIT_MW, VOLL, TINY = 1354.3, 10_000.0, 1.0


def unit_class(fuel, pmax):
    """RTS-GMLC unit type whose start-up, run-time and ramp data the unit takes (nearest size; our choice)."""
    if fuel == "ng": return "gas_CT" if pmax < 100 else "gas_CC"
    if fuel == "coal": return "coal_76" if pmax < 115 else ("coal_155" if pmax < 250 else "coal_350")
    return fuel


def group_units(case, uc):
    """Group identical thermal units. uc: table of class data (index = class)."""
    g, c, f = case["gen"], case["cost"], case["fuel"]
    rows = []
    for i in np.where(np.isin(f, list(H)) & (g[:, 8] > 0))[0]:
        pmax, pmin = g[i, 8], min(g[i, 9], g[i, 8])
        rows.append((f[i], unit_class(f[i], pmax), round(pmax, 4), round(pmin, 4), round(g[i, 6], 4), c[i, 4], c[i, 5], c[i, 6]))
    d = pd.DataFrame(rows, columns=["fuel", "cls", "pmax", "pmin", "mbase", "c2", "c1", "c0"])
    d = d.groupby(list(d.columns), as_index=False).size().rename(columns={"size": "n"})
    d["Hs"] = d.fuel.map(H) * d.mbase
    for k in ("start_per_MW", "min_up_h", "min_down_h", "ramp_frac_h"): d[k] = d.cls.map(uc[k])
    return d


def frequency_planes(path=os.path.join(HERE, "data", "frequency_rule.json")):
    j = json.load(open(path)); return np.array(j["planes"]), j["margin_GWs"]


def solve(case, load, wind, solar, costs="full", rule="none", k_em=0.0, phi=0.0, load_loss=1500.0, ffr_max=0.0,
          gap=0.001, time_limit=900, threads=1, uc=None):
    """costs: 'v11' (linear fuel cost, hours independent), 'quad' (full fuel curve, hours independent),
              'full' (fuel curve, start-up costs, minimum times, ramps).
    rule:  'none' (conventional), 'inertia' (version 1.1: each event held to the RoCoF of 2,750 MW at 100 GW s),
           'frequency' (100 GW s floor for the generator trip, and the fault held at or above 59.3 Hz)."""
    uc = pd.read_csv(os.path.join(HERE, "data", "unit_classes.csv"), index_col=0) if uc is None else uc
    d = group_units(case, uc); G, T = len(d), len(load); full = costs == "full"
    pmax, pmin, n = d.pmax.values, d.pmin.values, d.n.values; rng_ = pmax - pmin
    c2 = d.c2.values * (0 if costs == "v11" else 1); c1, c0 = d.c1.values, d.c0.values
    noload = c0 + c1 * pmin + c2 * pmin ** 2
    seg = [3 if c2[k] * rng_[k] ** 2 / 4 > 1e-3 * (noload[k] + c1[k] * rng_[k]) else 1 for k in range(G)]
    lb, ub, cost, integ, ix = [], [], [], [], {}

    def var(key, lo, hi, c, z=False):
        ix[key] = len(lb); lb.append(lo); ub.append(hi); cost.append(c); integ.append(z)
    R_, C_, V_, lo_, hi_ = [], [], [], [], []

    def row(lo, hi, terms):
        r = len(lo_); lo_.append(lo); hi_.append(hi)
        for j, v in terms: R_.append(r); C_.append(j); V_.append(v)
    inf = highspy.kHighsInf
    for t in range(T):
        for k in range(G):
            var(("u", k, t), 0, n[k], noload[k], True)
            w = rng_[k] / seg[k]
            for s in range(seg[k]):
                a = pmin[k] + s * w; var(("p", k, t, s), 0, n[k] * w, c1[k] + c2[k] * (2 * a + w))
            var(("r", k, t), 0, n[k] * RESERVE_FRAC * pmax[k], 0.0)
            if full: var(("v", k, t), 0, n[k], d.start_per_MW[k] * pmax[k]); var(("z", k, t), 0, n[k], 0.0)
        var(("w", t), 0, wind[t], -TINY); var(("s", t), 0, solar[t], -TINY); var(("ls", t), 0, load[t], VOLL)
        var(("F", t), 0, ffr_max, TINY)
    planes, margin = frequency_planes()
    for t in range(T):
        U = [ix["u", k, t] for k in range(G)]; P = [(ix["p", k, t, s], 1.0) for k in range(G) for s in range(seg[k])]
        W_, S_, F_ = ix["w", t], ix["s", t], ix["F", t]; Rv = [(ix["r", k, t], 1.0) for k in range(G)]
        row(load[t], load[t], [(U[k], pmin[k]) for k in range(G)] + P + [(W_, 1), (S_, 1), (ix["ls", t], 1)])
        for k in range(G):
            w = rng_[k] / seg[k]; ps = [ix["p", k, t, s] for s in range(seg[k])]
            for s in range(seg[k] - 1): row(-inf, 0, [(ps[s], 1), (U[k], -w)])
            row(-inf, 0, [(j, 1) for j in ps] + [(ix["r", k, t], 1), (U[k], -rng_[k])])
            row(-inf, 0, [(ix["r", k, t], 1), (U[k], -RESERVE_FRAC * pmax[k])])
            if not full: continue
            q = (t - 1) % T; v, z = ix["v", k, t], ix["z", k, t]
            row(0, 0, [(U[k], 1), (ix["u", k, q], -1), (v, -1), (z, 1)])
            mu, md = int(math.ceil(d.min_up_h[k])), int(math.ceil(d.min_down_h[k]))
            if mu >= T or md >= T or mu + md > T:              # cannot cycle within the day: on or off throughout
                row(0, 0, [(v, 1)]); row(0, 0, [(z, 1)])
            else:
                if mu > 0: row(-inf, 0, [(ix["v", k, (t - j) % T], 1) for j in range(mu)] + [(U[k], -1)])
                if md > 0: row(-inf, n[k], [(ix["z", k, (t - j) % T], 1) for j in range(md)] + [(U[k], 1)])
            ramp = d.ramp_frac_h[k] * pmax[k]
            if ramp < rng_[k]:
                pq = [ix["p", k, q, s] for s in range(seg[k])]
                row(-inf, 0, [(j, 1) for j in ps] + [(j, -1) for j in pq] + [(U[k], -ramp)])
                row(-inf, 0, [(j, 1) for j in pq] + [(j, -1) for j in ps] + [(ix["u", k, q], -ramp)])
        row(RESERVE_MW, inf, Rv)
        Hs = [(U[k], d.Hs[k]) for k in range(G)]
        if rule != "none": row(HCRIT, inf, Hs + [(W_, k_em)])                                      # generator trip
        a = HCRIT / DP_REF
        if rule == "inertia":
            if phi > 0:
                row(a * LARGEST_UNIT_MW, inf, Hs + [(W_, k_em * (1 - phi) - a * phi), (S_, -a * phi)])
                b = RESERVE_MW / DP_REF; row(b * LARGEST_UNIT_MW, inf, Rv + [(W_, -b * phi), (S_, -b * phi)])
            row(a * load_loss, inf, Hs + [(W_, k_em)])
        if rule == "frequency":
            for (al, af, ar, as_, aL, a0) in planes:       # E (GW s) >= al*dP + af*F + ar*R + as*S_on + aL*L + a0 + margin
                row(al * LARGEST_UNIT_MW / 1e3 + aL * load[t] / 1e3 + a0 + margin, inf,
                    [(U[k], (d.Hs[k] - as_ * pmax[k]) / 1e3) for k in range(G)] + [(j, -ar / 1e3) for j, _ in Rv]
                    + [(W_, (k_em * (1 - phi) - al * phi) / 1e3), (S_, -al * phi / 1e3), (F_, -af / 1e3)])
    m = highspy.HighsLp(); nv, nr = len(lb), len(lo_)
    M = sp.csc_matrix((V_, (R_, C_)), shape=(nr, nv))
    m.num_col_, m.num_row_ = nv, nr; m.col_cost_ = np.array(cost, float); m.col_lower_ = np.array(lb, float); m.col_upper_ = np.array(ub, float)
    m.row_lower_ = np.array(lo_, float); m.row_upper_ = np.array(hi_, float)
    m.a_matrix_.format_ = highspy.MatrixFormat.kColwise; m.a_matrix_.start_ = M.indptr; m.a_matrix_.index_ = M.indices; m.a_matrix_.value_ = M.data
    m.integrality_ = [highspy.HighsVarType.kInteger if z else highspy.HighsVarType.kContinuous for z in integ]
    h = highspy.Highs(); h.setOptionValue("output_flag", False); h.setOptionValue("mip_rel_gap", gap)
    h.setOptionValue("time_limit", float(time_limit)); h.setOptionValue("threads", threads)
    t0 = time.time(); h.passModel(m); h.run(); x = np.array(h.getSolution().col_value); info = h.getInfo()
    val = lambda key: x[ix[key]]
    u = np.array([[round(val(("u", k, t))) for t in range(T)] for k in range(G)])
    pp = np.array([[sum(val(("p", k, t, s)) for s in range(seg[k])) for t in range(T)] for k in range(G)])      # above minimum
    with np.errstate(divide="ignore", invalid="ignore"): each = np.where(u > 0, pmin[:, None] + pp / np.maximum(u, 1), 0)
    q2 = d.c2.values * (0 if costs == "v11" else 1)
    fuel = (u * (c0[:, None] + c1[:, None] * each + q2[:, None] * each ** 2)).sum()          # exact curve, not the segments
    start = sum(val(("v", k, t)) * d.start_per_MW[k] * pmax[k] for k in range(G) for t in range(T)) if full else 0.0
    w_, s_ = np.array([val(("w", t)) for t in range(T)]), np.array([val(("s", t)) for t in range(T)])
    uns = np.array([val(("ls", t)) for t in range(T)])
    hr = pd.DataFrame(dict(hour=range(T), load=load, wind=w_, solar=s_, spill=wind - w_ + solar - s_, unserved=uns,
        units_on=u.sum(0), S_on_MW=(u * pmax[:, None]).sum(0), H_sync_GWs=(u * d.Hs.values[:, None]).sum(0) / 1e3,
        R_MW=[sum(val(("r", k, t)) for k in range(G)) for t in range(T)], FFR_MW=[val(("F", t)) for t in range(T)],
        starts=[sum(val(("v", k, t)) for k in range(G)) if full else np.nan for t in range(T)],
        down_thermal_MW=np.minimum(pp, RESERVE_FRAC * pmax[:, None] * u).sum(0)))
    hr["H_eff_GWs"] = hr.H_sync_GWs + k_em * hr.wind / 1e3
    hr["E2_loss_MW"] = LARGEST_UNIT_MW + 0.1 * (hr.wind + hr.solar)
    hr["E2_Heff_GWs"] = hr.H_sync_GWs + 0.9 * k_em * hr.wind / 1e3
    st = h.modelStatusToString(h.getModelStatus())
    res = dict(status=st, cost_k=(fuel + start + VOLL * uns.sum()) / 1e3, fuel_k=fuel / 1e3, start_k=start / 1e3, gap_pct=100 * info.mip_gap,
        spill_MWh=hr.spill.sum(), min_inertia_GWs=hr.H_eff_GWs.min(), mean_units_on=hr.units_on.mean(), ffr_max_MW=hr.FFR_MW.max(),
        ffr_mean_MW=hr.FFR_MW.mean(), unserved_MWh=uns.sum(), solve_s=time.time() - t0)
    return res, hr, (d, u, pp, x, ix)


def day_inputs(case, day, folder=os.path.join(HERE, "data")):
    df = pd.read_csv(os.path.join(folder, f"ercot_{day}.csv")); k = case["base_load"] / 85000.0
    return (df.load_MW * k).values, (df.wind_MW * k).values, (df.solar_MW * k).values


def cases():
    """name -> settings. All use scenario B; the fault trips 10% of wind and solar output."""
    out = {}
    for lab, c in (("v1.1 costs", "v11"), ("full fuel curve", "quad"), ("all unit costs", "full")):
        out[f"{lab} | conventional"] = dict(costs=c, rule="none")
        for k in (0, 4):
            out[f"{lab} | trip, inertia rule | k_em={k}"] = dict(costs=c, rule="inertia", k_em=k)
            out[f"{lab} | trip+fault, inertia rule | k_em={k}"] = dict(costs=c, rule="inertia", k_em=k, phi=0.1)
    for k in (0, 4):
        out[f"all unit costs | trip+3,800 MW load loss, inertia rule | k_em={k}"] = dict(costs="full", rule="inertia", k_em=k, load_loss=3800.0)
        for f, lab in ((0.0, "no battery"), (450.0, "battery up to 450 MW"), (2200.0, "battery as needed")):
            out[f"all unit costs | trip+fault, frequency rule, {lab} | k_em={k}"] = dict(costs="full", rule="frequency", k_em=k, phi=0.1, ffr_max=f)
    return out


def run(day, names=None, folder="results_v1.2", **kw):
    """Run one day's cases (all, or those in names) and write <day>_results.csv and <day>_hourly.csv."""
    case = load_case(os.path.join(HERE, "case_ACTIVSg2000.m")); inp = day_inputs(case, day); os.makedirs(folder, exist_ok=True)
    rows, hours = [], []
    for name, s in cases().items():
        if names and name not in names: continue
        res, hr, _ = solve(case, *inp, **s, **kw); rows.append(dict(day=day, case=name, **res))
        hr.insert(0, "case", name); hr.insert(0, "day", day); hours.append(hr)
        print(day, "|", name, "|", res["status"], "| cost $%.1fk, gap %.3f%%, %.0f s" % (res["cost_k"], res["gap_pct"], res["solve_s"]), flush=True)
    return save(pd.DataFrame(rows), pd.concat(hours, ignore_index=True), day, folder)


def save(res, hrs, day, folder):
    lab = res.case.str.split(" | ", regex=False).str[0]
    base = {l: res.cost_k[(lab == l) & res.case.str.endswith("| conventional")] for l in lab.unique()}
    res["extra_cost_pct"] = [100 * (c / base[l].iloc[0] - 1) if len(base[l]) else np.nan for c, l in zip(res.cost_k, lab)]
    res["hours_below_100"] = [int((hrs.H_eff_GWs[hrs.case == c] < 99.999).sum()) for c in res.case]
    res.round(4).to_csv(f"{folder}/{day}_results.csv", index=False); hrs.round(4).to_csv(f"{folder}/{day}_hourly.csv", index=False)
    return res, hrs


if __name__ == "__main__":
    from multiprocessing import Pool
    days = sys.argv[1:] or ["2025-03-06", "2025-04-05", "2025-04-07"]
    with Pool(min(len(days), os.cpu_count())) as p: p.map(run, days)

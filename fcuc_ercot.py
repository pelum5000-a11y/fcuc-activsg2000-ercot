"""Frequency-constrained unit commitment on ACTIVSg2000 with 2025 ERCOT data.

ERCOT-checked parameters: 2,750 MW largest loss, critical inertia 100 GW*s,
action level 105 GW*s, alarm level 120 GW*s, inertia constants within ERCOT ranges.
Scenario A: synchronous reserve (calibration). Scenario B: 1,400 MW synchronous reserve.

Usage: python fcuc_ercot.py [2025-03-06 2025-04-05 2025-04-07]
"""
import re
import numpy as np
import highspy

# ---------------------------------------------------------------- case data
def load_case(path):
    t = open(path).read()

    def block(name):
        m = re.search(r"mpc\." + name + r"\s*=\s*\[(.*?)\];", t, re.S)
        rows = [r.split("%")[0].strip().rstrip(";") for r in m.group(1).strip().split("\n")]
        return np.array([[float(x) for x in r.split()] for r in rows if r])

    gen, cost, bus = block("gen"), block("gencost"), block("bus")
    fuel = re.findall(r"'(\w+)'", re.search(r"mpc\.genfuel\s*=\s*\{(.*?)\};", t, re.S).group(1))
    return dict(gen=gen, cost=cost, bus=bus, fuel=np.array(fuel), base_load=bus[:, 2].sum())

# ------------------------------------------------------------ parameters
DEFAULTS = dict(
    f0=60.0,              # Hz
    dP=2750.0,            # MW, ERCOT resource contingency: the two South Texas Project units
    rocof_max=1e9,        # ERCOT sets no RoCoF limit (not used when Hmin is given)
    df_nadir_max=0.7,     # Hz, 60 - 59.3 Hz first UFLS stage (not used when Hmin is given)
    Td=2.0,               # s (not used when Hmin is given)
    H={"coal": 4.0, "ng": 3.5, "nuclear": 4.1, "hydro": 2.5},  # s on mBase, within ERCOT's ranges by unit type
    reserve_frac=0.10,    # scenario A calibration (scenario B: 0.20)
    reserve_req=2750.0,   # MW, scenario A calibration (scenario B: 1,400 MW)
    Hmin=None,            # MW*s; ERCOT levels: 100,000 critical, 105,000 action, 120,000 alarm
    k_em=0.0,             # s, emulated inertia constant applied to dispatched wind MW
    spill_cost=1.0,       # $/MWh, removed from reported cost
    voll=10000.0,         # $/MWh, unserved energy
    mip_gap=0.001,
    time_limit=900,
)

# ----------------------------------------------------------------- model
def solve_uc(case, load, wind_av, solar_av, mode="fcuc", **kw):
    """mode: 'reserve' = conventional UC with primary reserve >= dP only;
             'fcuc'    = reserve plus RoCoF and nadir (inertia) constraints."""
    p = {**DEFAULTS, **kw}
    T = len(load)
    th = np.where(np.isin(case["fuel"], list(p["H"].keys())))[0]
    G = len(th)
    g = case["gen"][th]; c = case["cost"][th]; fuel = case["fuel"][th]
    Pmax, Pmin, mbase = g[:, 8], np.minimum(g[:, 9], g[:, 8]), g[:, 6]
    c1, c0 = c[:, 5], c[:, 6]
    Hs = np.array([p["H"][f] * m for f, m in zip(fuel, mbase)])  # MW*s per unit

    h = highspy.Highs(); h.setOptionValue("output_flag", False)
    h.setOptionValue("mip_rel_gap", p["mip_gap"]); h.setOptionValue("time_limit", float(p["time_limit"]))
    inf = highspy.kHighsInf
    idx = {}
    def add(name, lb, ub, cost, integer=False):
        i = h.getNumCol(); h.addVar(lb, ub); h.changeColCost(i, cost)
        if integer: h.changeColIntegrality(i, highspy.HighsVarType.kInteger)
        idx[name] = i; return i

    for t in range(T):
        for k in range(G):
            add(("u", k, t), 0, 1, c0[k], True)
            add(("p", k, t), 0, Pmax[k], c1[k])
            add(("r", k, t), 0, p["reserve_frac"] * Pmax[k], 0.0)
        add(("w", t), 0, wind_av[t], -p["spill_cost"])
        add(("s", t), 0, solar_av[t], -p["spill_cost"])
        add(("ls", t), 0, load[t], p["voll"])

    def row(lo, hi, cols, vals):
        h.addRow(lo, hi, len(cols), np.array(cols, dtype=np.int32), np.array(vals, dtype=float))

    for t in range(T):
        # power balance
        cols = [idx[("p", k, t)] for k in range(G)] + [idx[("w", t)], idx[("s", t)], idx[("ls", t)]]
        row(load[t], load[t], cols, [1.0] * len(cols))
        for k in range(G):
            u, pp, r = idx[("u", k, t)], idx[("p", k, t)], idx[("r", k, t)]
            row(0, inf, [pp, u], [1.0, -Pmin[k]])                  # p >= Pmin*u
            row(-inf, 0, [pp, r, u], [1.0, 1.0, -Pmax[k]])         # p + r <= Pmax*u
            row(-inf, 0, [r, u], [1.0, -p["reserve_frac"] * Pmax[k]])
        row(p.get("reserve_req", p["dP"]), inf, [idx[("r", k, t)] for k in range(G)], [1.0] * G)  # primary reserve requirement
        if mode == "fcuc" and p.get("events"):
            # v1.1 multi-event check. Each event e loses dP_e = dP_fixed + phi*(wind + solar) MW,
            # where phi is the share of IBR output that fails to ride through. Tripped wind also
            # loses its emulated inertia. Required inertia and reserve scale with event size, so
            # every event is held to the same initial RoCoF as the reference loss (p["dP"]) at Hmin.
            a = p["Hmin"] / p["dP"]                 # MW*s of inertia per MW lost
            b = p.get("reserve_req", p["dP"]) / p["dP"]   # MW of reserve per MW lost
            for e in p["events"]:
                phi = e.get("phi", 0.0)
                cols = [idx[("u", k, t)] for k in range(G)] + [idx[("w", t)], idx[("s", t)]]
                row(a * e["dP"], inf, cols, list(Hs) + [p["k_em"] * (1 - phi) - a * phi, -a * phi])
                if e.get("kind", "under") == "under" and phi > 0:
                    rcols = [idx[("r", k, t)] for k in range(G)] + [idx[("w", t)], idx[("s", t)]]
                    row(b * e["dP"], inf, rcols, [1.0] * G + [-b * phi, -b * phi])
        elif mode == "fcuc":
            Hcols = [idx[("u", k, t)] for k in range(G)] + [idx[("w", t)]]
            Hvals = list(Hs) + [p["k_em"]]
            Hmin_rocof = p["dP"] * p["f0"] / (2 * p["rocof_max"])
            # Nadir with primary response R >= dP delivered linearly over Td:
            # df_nadir = f0*dP*Td/(4*H)  ->  H >= f0*dP*Td/(4*df_max)
            Hmin_nadir = p["f0"] * p["dP"] * p["Td"] / (4 * p["df_nadir_max"])
            row(p["Hmin"] if p.get("Hmin") else max(Hmin_rocof, Hmin_nadir), inf, Hcols, Hvals)

    h.run()
    sol = np.array(h.getSolution().col_value)
    info = h.getInfo()
    out = dict(status=h.modelStatusToString(h.getModelStatus()), cost=info.objective_function_value + p["spill_cost"] * float(sum(wind_av) + sum(solar_av)),
               gap=info.mip_gap, hours=[])
    for t in range(T):
        u = np.array([sol[idx[("u", k, t)]] for k in range(G)]).round()
        r = sum(sol[idx[("r", k, t)]] for k in range(G))
        w = sol[idx[("w", t)]]; s = sol[idx[("s", t)]]
        H = float(Hs @ u + p["k_em"] * w)
        R = max(r, 1e-6)
        out["hours"].append(dict(
            hour=t, load=load[t], wind=w, wind_spill=wind_av[t] - w, solar=s, solar_spill=solar_av[t] - s,
            units_on=int(u.sum()), H_GWs=H / 1000, R_MW=r,
            rocof=p["dP"] * p["f0"] / (2 * H),
            nadir_Hz=p["f0"] - p["f0"] * p["dP"] ** 2 * p["Td"] / (4 * H * R) if R >= p["dP"] else float("nan"),
            unserved=sol[idx[("ls", t)]]))
        if p.get("check_events"):
            # Post-check every event, whether or not it was a constraint in this run
            pk = np.array([sol[idx[("p", k, t)]] for k in range(G)])
            hr = out["hours"][-1]
            rocof_lim = p["dP"] * p["f0"] / (2 * p["Hmin"])   # Hz/s, reference loss at Hmin
            worst, worst_ratio = None, 0.0
            for e in p["check_events"]:
                phi = e.get("phi", 0.0)
                dPe = e["dP"] + phi * (w + s)
                He = float(Hs @ u + p["k_em"] * (1 - phi) * w)
                rocof_e = dPe * p["f0"] / (2 * He)
                hr[f"{e['name']}_MW"] = dPe
                hr[f"{e['name']}_Hreq_GWs"] = p["Hmin"] * dPe / p["dP"] / 1000
                hr[f"{e['name']}_Heff_GWs"] = He / 1000
                hr[f"{e['name']}_rocof"] = rocof_e
                if rocof_e / rocof_lim > worst_ratio:
                    worst, worst_ratio = e["name"], rocof_e / rocof_lim
            hr["rocof_limit"] = rocof_lim
            hr["binding_event"] = worst
            hr["worst_rocof_ratio"] = worst_ratio
            down = np.minimum(pk - Pmin * u, p["reserve_frac"] * Pmax * u).clip(min=0).sum()
            hr["down_response_MW"] = float(down + w + s)   # thermal governor headroom + IBR curtailment
            hr["down_thermal_MW"] = float(down)              # v1.1: thermal headroom alone
            hr["S_on_MW"] = float(Pmax @ u)                  # v1.1: rating of committed synchronous units
    return out

import os, time
import numpy as np, pandas as pd
ERCOT_PEAK_MW = 85000   # scaling reference: profiles are scaled by case load / 85,000 MW
SCENARIOS = {"A": dict(reserve_frac=0.10, reserve_req=2750.0),
             "B": dict(reserve_frac=0.20, reserve_req=1400.0)}

def run_day(case, csv_path, scenario, runs, growth=1.0):
    df = pd.read_csv(csv_path)
    k = case["base_load"] / ERCOT_PEAK_MW
    load = (df.load_MW * k).values
    wind, solar = growth * (df.wind_MW * k).values, growth * (df.solar_MW * k).values
    rows, hourly = [], {}
    for name, kw in runs:
        t0 = time.time()
        r = solve_uc(case, load, wind, solar, **SCENARIOS[scenario], **kw)
        h = pd.DataFrame(r["hours"])
        rows.append(dict(day=os.path.basename(csv_path)[6:16], scenario=scenario, growth=growth, case=name,
                         status=r["status"], cost_k=round(r["cost"] / 1e3, 1), gap_pct=round(100 * r["gap"], 3),
                         spill_MWh=round((h.wind_spill + h.solar_spill).sum(), 1), min_inertia_GWs=round(h.H_GWs.min(), 1),
                         hours_below_120=int((h.H_GWs < 119.95).sum()), hours_below_105=int((h.H_GWs < 104.95).sum()),
                         hours_below_100=int((h.H_GWs < 99.95).sum()), mean_units_on=round(h.units_on.mean(), 1),
                         unserved_MWh=round(h.unserved.sum(), 1), solve_s=round(time.time() - t0)))
        if "binding_event" in h:
            for ev in [c[:-6] for c in h.columns if c.endswith("_rocof") and c != "rocof"]:
                lim = h.rocof_limit.iloc[0]
                rows[-1][f"{ev}_hours_over_limit"] = int((h[f"{ev}_rocof"] > lim * 1.001).sum())
                rows[-1][f"{ev}_max_MW"] = round(h[f"{ev}_MW"].max())
                rows[-1][f"{ev}_hours_binding"] = int((h.binding_event == ev).sum())
            rows[-1]["min_down_response_MW"] = round(h.down_response_MW.min())
        hourly[name] = h
        print(rows[-1])
    return pd.DataFrame(rows), pd.concat(hourly)

RUNS_A = [("UC", dict(mode="reserve"))] + [(f"FCUC Hmin={H} k_em={e}", dict(mode="fcuc", Hmin=H * 1000.0, k_em=float(e)))
          for H, e in [(105, 0), (120, 0), (120, 1), (120, 2)]]
RUNS_B = [("UC", dict(mode="reserve"))] + [(f"FCUC Hmin={H} k_em={e}", dict(mode="fcuc", Hmin=H * 1000.0, k_em=float(e)))
          for H, e in [(100, 0), (100, 1), (100, 2), (100, 4), (105, 0), (105, 1), (120, 0), (120, 1)]]

# ------------------------------------------------- v1.1: several events every hour
LARGEST_UNIT_MW = 1354.3   # largest single unit in ACTIVSg2000 (nuclear)
LOAD_LOSS_MW = 1500.0      # data-centre load loss, NERC incident review (Jan 2025) of the July 2024 Virginia event

def events(phi):
    """E1 generator trip (ERCOT's 2,750 MW resource contingency);
    E2 fault that trips the largest unit, with share phi of wind and solar output failing to ride
       through (the June 2022 Odessa disturbance lost 2,560 MW, including 1,709 MW of solar);
    E3 sudden loss of a 1,500 MW data-centre load (over-frequency)."""
    return [dict(name="E1_gen_trip", dP=2750.0),
            dict(name="E2_fault_IBR_trip", dP=LARGEST_UNIT_MW, phi=phi),
            dict(name="E3_load_loss", dP=LOAD_LOSS_MW, kind="over")]

LARGE_LOAD_LOSS_MW = 3800.0   # v1.1: data-centre load loss in Virginia, July 2026 (NERC, Oct 2026)

def events_all(phi, large=False):
    """E1 to E3, plus E4 (3,800 MW load loss) when large=True."""
    ev = events(phi)
    if large:
        ev.append(dict(name="E4_large_load_loss", dP=LARGE_LOAD_LOSS_MW, kind="over"))
    return ev

def runs_frequency():
    out = [(f"UC phi={phi}", dict(mode="reserve", Hmin=100_000.0, check_events=events_all(phi, True))) for phi in (0.0, 0.1)]
    for large in (False, True):
        tag = "3800" if large else "1500"
        out += [(f"FCUC load loss {tag} phi={phi} k_em={e}",
                 dict(mode="fcuc", Hmin=100_000.0, k_em=float(e), events=events_all(phi, large),
                      check_events=events_all(phi, True)))
                for phi in (0.0, 0.1) for e in (0, 4)]
    return out

PHIS = [0.0, 0.05, 0.10, 0.15]   # share of IBR output that fails to ride through (assumed, for sensitivity)
KEMS = [0, 2, 4]           # s, emulated inertia from wind

def runs_events():
    out = [(f"UC phi={phi}", dict(mode="reserve", Hmin=100_000.0, check_events=events(phi))) for phi in PHIS]
    out += [(f"FCUC events phi={phi} k_em={e}",
             dict(mode="fcuc", Hmin=100_000.0, k_em=float(e), events=events(phi), check_events=events(phi)))
            for phi in PHIS for e in KEMS]
    return out

if __name__ == "__main__" and "--frequency" in __import__("sys").argv:
    import sys
    case = load_case("case_ACTIVSg2000.m")
    os.makedirs("results_v1.1", exist_ok=True)
    days = [a for a in sys.argv[1:] if not a.startswith("--")] or ["2025-03-06", "2025-04-05", "2025-04-07"]
    for d in days:
        res, hrs = run_day(case, f"data/ercot_{d}.csv", "B", runs_frequency())
        res.to_csv(f"results_v1.1/{d}_freq_results.csv", index=False)
        hrs.to_csv(f"results_v1.1/{d}_freq_hourly.csv")
    sys.exit()

if __name__ == "__main__" and "--events" in __import__("sys").argv:
    import sys
    case = load_case("case_ACTIVSg2000.m")
    os.makedirs("results_v1.1", exist_ok=True)
    days = [a for a in sys.argv[1:] if not a.startswith("--")] or ["2025-03-06", "2025-04-05", "2025-04-07"]
    for d in days:
        res, hrs = run_day(case, f"data/ercot_{d}.csv", "B", runs_events())
        res.to_csv(f"results_v1.1/{d}_events_results.csv", index=False)
        hrs.to_csv(f"results_v1.1/{d}_events_hourly.csv")
    sys.exit()

if __name__ == "__main__":
    import sys, urllib.request
    if not os.path.exists("case_ACTIVSg2000.m"):
        urllib.request.urlretrieve("https://raw.githubusercontent.com/MATPOWER/matpower/master/data/case_ACTIVSg2000.m", "case_ACTIVSg2000.m")
    case = load_case("case_ACTIVSg2000.m")
    os.makedirs("results", exist_ok=True)
    days = sys.argv[1:] or ["2025-03-06", "2025-04-05", "2025-04-07"]
    for d in days:
        for sc, runs in (("A", RUNS_A), ("B", RUNS_B)):
            res, hrs = run_day(case, f"data/ercot_{d}.csv", sc, runs)
            res.to_csv(f"results/{d}_scenario{sc}_results.csv", index=False)
            hrs.to_csv(f"results/{d}_scenario{sc}_hourly.csv")

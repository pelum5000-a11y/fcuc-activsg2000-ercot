"""v1.1: aggregate system frequency response for every hour and event.

For each scheduled hour and each event, simulates the first 30 seconds of system frequency with one
swing equation for the whole grid:

    (2 E / f0) d(df)/dt = P_gov + P_lr + P_ufls + P_ibr - D L df / f0 + imbalance

E      effective kinetic energy for the event (MW s), from the schedule (synchronous units plus
       emulated inertia from wind that stays connected)
P_gov  primary response of committed synchronous units: 5% droop on their rating, a deadband,
       a first-order lag, capped at the scheduled reserve (upwards) or thermal headroom (downwards)
P_lr   load resources on under-frequency relays: trip at 59.7 Hz, full response 0.5 s later
P_ufls first stage of under-frequency load shedding (off by default: a fall below 59.3 Hz is flagged,
       and the curve shows how far frequency would fall if no load were shed)
P_ibr  over-frequency droop of wind and solar (downwards only)
D      load damping

The model is a screening tool. It has no network, no voltage effects and one aggregate governor.
Parameters marked "assumed" are typical values, not ERCOT data.
"""
import numpy as np
import pandas as pd

P = dict(
    f0=60.0,
    droop=0.05,          # assumed: 5% droop on committed synchronous capacity
    gov_db=0.017,        # Hz, assumed governor deadband
    gov_T=None,          # s, aggregate governor and turbine lag: set by calibrate()
    lr_MW=1400.0,        # assumed: load resources covering the rest of the 2,750 MW in scenario B
    lr_trip=59.7,        # Hz, ERCOT load resources on under-frequency relays
    lr_delay=0.5,        # s, full response in 30 cycles
    ufls_f=59.3,         # Hz, first UFLS stage (ERCOT)
    ufls_share=0.0,      # 0: load shedding is flagged, not simulated (ERCOT's first stage sheds 5% of load)
    ufls_delay=0.2,      # s, assumed relay and breaker time
    damping=1.0,         # assumed: 1% load change per 1% frequency change
    ibr_db=0.036,        # Hz, assumed over-frequency deadband of wind and solar
    ibr_droop=0.05,      # assumed 5% over-frequency droop
    ibr_T=1.0,           # s, assumed
    t_end=30.0,
    dt=0.005,
)

UNDER = {"E1_gen_trip", "E2_fault_IBR_trip"}


def event_rows(hourly):
    """One row per case, hour and event, with what the simulation needs."""
    evs = [c[:-6] for c in hourly.columns if c.endswith("_rocof") and c != "rocof"]
    rows = []
    for ev in evs:
        d = hourly[["case", "hour", "load", "wind", "solar", "R_MW", "S_on_MW", "down_thermal_MW"]].copy()
        d["event"] = ev
        d["dP"] = hourly[f"{ev}_MW"].values
        d["E_MWs"] = hourly[f"{ev}_Heff_GWs"].values * 1000.0
        d["under"] = ev in UNDER
        rows.append(d)
    return pd.concat(rows, ignore_index=True)


def simulate(rows, p=P, keep=None):
    """Simulate all rows at once. Returns per-row metrics; with keep (a boolean mask), also the
    time series of the kept rows."""
    n = len(rows)
    f0, dt = p["f0"], p["dt"]
    E = rows.E_MWs.values
    M = 2 * E / f0
    L = rows.load.values
    under = rows.under.values
    imb = np.where(under, -rows.dP.values, rows.dP.values)          # generation minus load, MW
    K = rows.S_on_MW.values / (p["droop"] * f0)                      # MW/Hz
    up_cap, dn_cap = rows.R_MW.values, rows.down_thermal_MW.values
    ibr = (rows.wind.values + rows.solar.values)
    Kibr = ibr / (p["ibr_droop"] * f0)

    df = np.zeros(n); pg = np.zeros(n); pi = np.zeros(n)
    t_lr = np.full(n, np.inf); t_uf = np.full(n, np.inf)
    ext = np.zeros(n); t_ext = np.zeros(n)
    steps = int(p["t_end"] / dt)
    series = [] if keep is not None else None
    for k in range(steps):
        t = k * dt
        # under-frequency: governors up; over-frequency: governors down
        tgt = np.where(df < -p["gov_db"], np.minimum(K * (-df - p["gov_db"]), up_cap),
              np.where(df > p["gov_db"], -np.minimum(K * (df - p["gov_db"]), dn_cap), 0.0))
        pg += (tgt - pg) * dt / p["gov_T"]
        tgt_i = np.where(df > p["ibr_db"], -np.minimum(Kibr * (df - p["ibr_db"]), ibr), 0.0)
        pi += (tgt_i - pi) * dt / p["ibr_T"]
        t_lr = np.where((f0 + df < p["lr_trip"]) & np.isinf(t_lr), t, t_lr)
        t_uf = np.where((f0 + df < p["ufls_f"]) & np.isinf(t_uf), t, t_uf)
        plr = np.where(t >= t_lr + p["lr_delay"], p["lr_MW"], 0.0)
        puf = np.where(t >= t_uf + p["ufls_delay"], p["ufls_share"] * L, 0.0)
        acc = (imb + pg + pi + plr + puf - p["damping"] * L * df / f0) / M
        df = df + acc * dt
        worse = np.where(under, df < ext, df > ext)
        ext = np.where(worse, df, ext); t_ext = np.where(worse, t + dt, t_ext)
        if keep is not None and k % 20 == 0:
            series.append((t + dt, f0 + df[keep]))
    out = rows.copy()
    out["rocof_initial"] = np.abs(imb) * f0 / (2 * E)
    out["extreme_Hz"] = f0 + ext
    out["t_extreme_s"] = t_ext
    out["f_30s_Hz"] = f0 + df
    out["ufls"] = np.isfinite(t_uf)
    out["lr_deployed"] = np.isfinite(t_lr)
    if keep is None:
        return out
    ts = pd.DataFrame({"t": [s[0] for s in series]})
    vals = np.array([s[1] for s in series])
    for j, idx in enumerate(np.flatnonzero(keep)):
        ts[idx] = vals[:, j]
    return out, ts


def calibrate(S_on, load, p=P, H_crit=100_000.0, dP=2750.0, R=1400.0, target=59.3):
    """Set the one free parameter, the governor lag, so that a 2,750 MW loss at ERCOT's critical
    inertia of 100 GW s just reaches the first load-shedding stage (59.3 Hz), with 1,400 MW of
    synchronous reserve. Bisection on the lag."""
    r = pd.DataFrame(dict(case=["cal"], hour=0, load=load, wind=0.0, solar=0.0, R_MW=R, S_on_MW=S_on,
                          down_thermal_MW=5000.0, event="E1_gen_trip", dP=dP, E_MWs=H_crit, under=True))
    lo, hi = 0.1, 10.0
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        q = dict(p, gov_T=mid)
        if simulate(r, q).extreme_Hz.iloc[0] > target:
            lo = mid
        else:
            hi = mid
    p["gov_T"] = 0.5 * (lo + hi)
    return p["gov_T"]


if __name__ == "__main__":
    print("calibrated governor lag", round(calibrate(40000.0, 45000.0), 2), "s")
    # check: E1 at ERCOT's critical inertia with 1,400 MW of synchronous reserve
    r = pd.DataFrame(dict(case=["check"] * 3, hour=0, load=45000.0, wind=10000.0, solar=0.0, R_MW=1400.0,
                          S_on_MW=40000.0, down_thermal_MW=5000.0, event="E1_gen_trip",
                          dP=2750.0, E_MWs=[90000.0, 100000.0, 120000.0], under=True))
    print(simulate(r)[["E_MWs", "rocof_initial", "extreme_Hz", "t_extreme_s", "ufls"]])


def analyse(hourly, p=P):
    """Calibrate on the schedules that hold exactly ERCOT's critical inertia (FCUC, no IBR trip,
    no emulated inertia), then simulate every case, hour and event."""
    ref = hourly[hourly.case.str.contains("phi=0.0 k_em=0") & hourly.case.str.startswith("FCUC")]
    ref = ref if len(ref) else hourly
    calibrate(float(ref.S_on_MW.median()), float(ref.load.median()), p)
    return simulate(event_rows(hourly), p)

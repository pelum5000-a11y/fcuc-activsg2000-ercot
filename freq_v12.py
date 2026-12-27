"""Version 1.2 frequency model: the version 1.1 swing equation plus a battery step, and its checks.

The governor, load-resource, damping and over-frequency parameters are those of version 1.1 (freq_response.py),
unchanged. Fast frequency response (FFR) from batteries is a step that starts when frequency reaches 59.85 Hz and
is full 0.25 s later, the settings of ERCOT's FFR service.

Usage: python freq_v12.py            runs the checks against measured ERCOT events (data/ercot_events.csv),
                                     then simulates every hour of every schedule in results_v1.2
       python freq_v12.py --fit      refits the linear frequency rule in data/frequency_rule.json
"""
import json, os, sys
import numpy as np, pandas as pd
import freq_response as fr

HERE = os.path.dirname(os.path.abspath(__file__))
FFR_TRIP_HZ, FFR_DELAY_S = 59.85, 0.25
KE_PER_MW = 4.356                              # s: inertia per MW of plant online in those schedules


def calibrated(S_on=22994.35, load=37159.94861723529):
    """Version 1.1 calibration: a 2,750 MW loss at 100 GW s just reaches 59.3 Hz. S_on and load (MW) are the medians of
    the version 1.1 schedules that hold exactly 100 GW s. Returns the parameter set, S_on and load."""
    fr.calibrate(S_on, load); return dict(fr.P), S_on, load


def simulate(E, S_on, L, dP, R, F=0.0, under=True, wind=0.0, solar=0.0, down=5000.0, p=None, t_end=30.0, dt=0.005, keep=False):
    """E: kinetic energy, MW s. S_on: synchronous plant online, MW. L: load. dP: size of loss. R: governor reserve cap.
    F: battery step. All MW. Returns (extreme frequency, time of extreme) and, with keep=True, the time series."""
    p = p or fr.P
    E, S_on, L, dP, R, F, wind, solar, down = np.broadcast_arrays(*[np.asarray(x, float) for x in (E, S_on, L, dP, R, F, wind, solar, down)])
    n = E.shape; M = 2 * E / 60; K = S_on / (p["droop"] * 60); ibr = wind + solar; Ki = ibr / (p["ibr_droop"] * 60); sg = -1.0 if under else 1.0
    df, pg, pi, ext, te = (np.zeros(n) for _ in range(5)); t_lr, t_f = np.full(n, np.inf), np.full(n, np.inf); out = []
    for k in range(int(round(t_end / dt))):
        t = k * dt
        tgt = np.where(df < -p["gov_db"], np.minimum(K * (-df - p["gov_db"]), R), np.where(df > p["gov_db"], -np.minimum(K * (df - p["gov_db"]), down), 0.0))
        pg = pg + (tgt - pg) * dt / p["gov_T"]
        ti = np.where(df > p["ibr_db"], -np.minimum(Ki * (df - p["ibr_db"]), ibr), 0.0); pi = pi + (ti - pi) * dt / p["ibr_T"]
        t_lr = np.where((60 + df < p["lr_trip"]) & np.isinf(t_lr), t, t_lr); t_f = np.where((60 + df < FFR_TRIP_HZ) & np.isinf(t_f), t, t_f)
        fast = np.where(t >= t_lr + p["lr_delay"], p["lr_MW"], 0.0) + np.where(t >= t_f + FFR_DELAY_S, F, 0.0)
        df = df + (sg * dP + pg + pi + fast - p["damping"] * L * df / 60) / M * dt
        w = (df < ext) if under else (df > ext); ext = np.where(w, df, ext); te = np.where(w, t + dt, te)
        if keep and k % 10 == 0: out.append((t + dt, 60 + df.copy()))
    return (60 + ext, te, out) if keep else (60 + ext, te)


def critical_inertia(F=0.0, lr=1400.0, target=59.3, S_on=None, L=None, p=None):
    """Inertia (GW s) at which a 2,750 MW loss just reaches the target, with F MW of FFR and lr MW of load resources."""
    lo, hi = 20e3, 300e3
    for _ in range(30):
        m = (lo + hi) / 2
        ok = simulate(m, S_on, L, 2750.0, 1400.0, F, p=dict(p or fr.P, lr_MW=lr), t_end=15)[0] > target
        lo, hi = (lo, m) if ok else (m, hi)
    return hi / 1000


def ffr_needed(E, S_on, L, dP, R, F0=0.0, target=59.3, top=6000.0):
    """Extra battery step (MW) needed on top of F0 to hold the target, by bisection."""
    lo, hi = np.zeros(len(E)), np.full(len(E), top); ok0 = simulate(E, S_on, L, dP, R, F0, t_end=12)[0] >= target
    for _ in range(13):
        m = (lo + hi) / 2; ok = simulate(E, S_on, L, dP, R, np.asarray(F0) + m, t_end=12)[0] >= target
        hi, lo = np.where(ok, m, hi), np.where(ok, lo, m)
    return np.where(ok0, 0.0, hi)


def check_events(path=os.path.join(HERE, "data", "ercot_events.csv")):
    """Compare the model, with nothing refitted, with measured ERCOT frequency events."""
    ev = pd.read_csv(path); s, t = simulate(ev.inertia_MWs.values, ev.inertia_MWs.values / KE_PER_MW, ev.load_MW.values, ev.loss_MW.values, 2300.0)
    ev["model_drop_Hz"] = 60 - s; ev["model_t_low_s"] = t; ev["error_Hz"] = ev.model_drop_Hz - ev.drop_Hz
    e = ev.error_Hz; stats = dict(events=len(ev), mean_error_Hz=float(e.mean()), mean_abs_error_Hz=float(e.abs().mean()), mean_drop_Hz=float(ev.drop_Hz.mean()),
                                  correlation=float(np.corrcoef(ev.drop_Hz, ev.model_drop_Hz)[0, 1]), too_small=int((e < 0).sum()))
    # Odessa, 4 June 2022 12:59:26. Inertia, load, loss and frequency: ERCOT Monthly Operations Report, June 2022.
    # Generator reserve and load resources that responded: NERC and Texas RE, December 2022 (which gives 2,555 MW lost).
    E, L, start, rows = 310.669, 55412.0, 60.005, []
    for lab, dP, R in (("ERCOT figures", 2519.0, 1227.0), ("NERC loss of 2,555 MW", 2555.0, 1227.0), ("governor reserve 2,300 MW", 2519.0, 2300.0)):
        f, tt = simulate([E * 1e3], [E * 1e3 / KE_PER_MW], [L], [dP], [R], p=dict(fr.P, lr_MW=1116.0))
        rows.append(dict(case=lab, inertia_GWs=E, governor_MW=R, load_resources_MW=1116, loss_MW=dP, model_drop_Hz=60 - float(f[0]), model_low_Hz=start - 60 + float(f[0]), model_t_low_s=float(tt[0]), measured_drop_Hz=0.305, measured_low_Hz=59.700, measured_t_low_s=3.0))
    return ev, pd.DataFrame(rows), stats


def check_schedules(folder="results_v1.2", days=("2025-03-06", "2025-04-05", "2025-04-07")):
    """Simulate the generator trip (E1) and the 10% fault (E2) in every hour of every version 1.2 schedule."""
    calibrated(); h = pd.concat(pd.read_csv(f"{folder}/{d}_hourly.csv") for d in days).reset_index(drop=True)
    a = (h.S_on_MW.values, h.load.values); R, F = h.R_MW.values, h.FFR_MW.values; E1, E2 = h.H_eff_GWs.values * 1e3, h.E2_Heff_GWs.values * 1e3
    h["E1_low_Hz"], h["E2_low_Hz"] = simulate(E1, *a, 2750.0, R, F)[0], simulate(E2, *a, h.E2_loss_MW.values, R, F)[0]
    h["E2_rocof"] = h.E2_loss_MW * 30 / E2
    h["battery_for_59.4_MW"] = np.where(h.case.str.contains("fault"), F + ffr_needed(E2, *a, h.E2_loss_MW.values, R, F, target=59.4), np.nan)
    out = h.groupby(["day", "case"], sort=False).agg(E1_lowest_Hz=("E1_low_Hz", "min"), E1_hours_below_59_3=("E1_low_Hz", lambda x: int((x < 59.295).sum())),
        E2_lowest_Hz=("E2_low_Hz", "min"), E2_hours_below_59_3=("E2_low_Hz", lambda x: int((x < 59.295).sum())), E2_largest_loss_MW=("E2_loss_MW", "max"),
        E2_max_initial_rocof=("E2_rocof", "max"), battery_max_MW=("FFR_MW", "max"), battery_mean_MW=("FFR_MW", "mean"), battery_max_for_59_4_MW=("battery_for_59.4_MW", "max"),
        governor_reserve_max_MW=("R_MW", "max")).reset_index()
    h[["day", "case", "hour", "E1_low_Hz", "E2_low_Hz", "E2_loss_MW", "FFR_MW"]].round(4).to_csv(f"{folder}/frequency_hourly.csv", index=False)
    out.round(4).to_csv(f"{folder}/frequency_check.csv", index=False); return h, out


def fit_rule(K=8, seed=1):
    """Linear rule: inertia needed to hold 59.3 Hz as the maximum of K planes, fitted to 6,000 simulated points."""
    from scipy.stats import qmc
    lo, hi = np.array([2000, 0, 1400, 12e3, 32e3]), np.array([4600, 2200, 3600, 60e3, 41e3])
    X = lo + qmc.Sobol(5, seed=seed).random(8192)[:6000] * (hi - lo); a, b = np.full(6000, 10e3), np.full(6000, 400e3)
    for _ in range(16):
        m = (a + b) / 2; ok = simulate(m, X[:, 3], X[:, 4], X[:, 0], X[:, 2], X[:, 1], t_end=12, dt=0.01)[0] >= 59.3
        b, a = np.where(ok, m, b), np.where(ok, a, m)
    y = b / 1000; use = (y > 25) & (y < 220); A = np.c_[X / 1000, np.ones(6000)][use]; y = y[use]; best = None
    for s in range(12):
        r = np.random.default_rng(s); c = A[r.choice(len(A), K, False)]; sd = A.std(0) + 1e-9
        lab = np.argmin((((A[:, None] - c[None]) / sd) ** 2).sum(2), 1); B = np.zeros((K, 6))
        for _ in range(60):
            for j in range(K):
                if (lab == j).sum() > 12: B[j] = np.linalg.lstsq(A[lab == j], y[lab == j], rcond=None)[0]
            new = np.argmax(A @ B.T, 1)
            if (new == lab).all(): break
            lab = new
        e = (A @ B.T).max(1) - y; q = float(np.sqrt((e ** 2).mean()))
        if best is None or q < best[0]: best = (q, B.copy(), float(-np.quantile(e, 0.005)))
    return best


if __name__ == "__main__":
    p, S, L = calibrated()
    if "--fit" in sys.argv:
        q, B, margin = fit_rule(); j = json.load(open(os.path.join(HERE, "data", "frequency_rule.json")))
        j.update(rmse_GWs=round(q, 2), margin_GWs=round(margin, 2), planes=np.round(B, 3).tolist())
        json.dump(j, open(os.path.join(HERE, "data", "frequency_rule.json"), "w"), indent=1)
    ev, od, c = check_events(); os.makedirs("results_v1.2", exist_ok=True)
    ev.round(4).to_csv("results_v1.2/measured_events.csv", index=False); od.round(3).to_csv("results_v1.2/odessa_2022.csv", index=False)
    print(ev[["time", "loss_MW", "drop_Hz", "model_drop_Hz", "error_Hz"]].round(3).to_string()); print(od.round(3).to_string()); print(c)
    print("critical inertia: no FFR %.1f; 450 MW FFR in place of load resources %.1f; on top %.1f GW s"
          % (critical_inertia(0, S_on=S, L=L), critical_inertia(450, 950, S_on=S, L=L), critical_inertia(450, S_on=S, L=L)))
    if os.path.exists("results_v1.2/2025-03-06_hourly.csv"): print(check_schedules()[1].round(3).to_string())

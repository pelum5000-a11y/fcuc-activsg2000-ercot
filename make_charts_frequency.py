"""v1.1 frequency charts: frequency trajectories, hourly nadir and the 3,800 MW load-loss case."""
import os
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import freq_response as fr

DAYS = ["2025-03-06", "2025-04-05", "2025-04-07"]
LABEL = {"2025-03-06": "6 March 2025", "2025-04-05": "5 April 2025", "2025-04-07": "7 April 2025"}
C = dict(ink="#1B2A33", grid="#DDE5E8", uc="#C44536", fc0="#8A9BA8", fc4="#0F6E7A", ref="#1B2A33")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})


def load_hourly(folder="results_v1.1", days=DAYS):
    out = []
    for d in days:
        h = pd.read_csv(f"{folder}/{d}_freq_hourly.csv")
        h = h.rename(columns={h.columns[0]: "case"}).drop(columns=[h.columns[1]])
        h["day"] = d
        out.append(h)
    return pd.concat(out, ignore_index=True)


def run_analysis(folder="results_v1.1", days=DAYS):
    h = load_hourly(folder, days)
    fr.calibrate(float(h[h.case == "FCUC load loss 1500 phi=0.0 k_em=0"].S_on_MW.median()),
                 float(h[h.case == "FCUC load loss 1500 phi=0.0 k_em=0"].load.median()))
    rows = fr.event_rows(h.assign(case=h.day + "|" + h.case))
    sim = fr.simulate(rows)
    sim[["day", "case"]] = sim.case.str.split("|", expand=True)
    sim.to_csv(f"{folder}/frequency_response.csv", index=False)
    return h, rows, sim


def charts(folder="results_v1.1", outdir="charts", days=DAYS):
    os.makedirs(outdir, exist_ok=True)
    h, rows, sim = run_analysis(folder, days)
    uc = h[h.case.str.startswith("UC")]
    d0, h0 = uc.loc[uc.H_GWs.idxmin(), ["day", "hour"]]      # lowest-inertia hour under conventional UC

    # 1. trajectories at the lowest-inertia hour of 6 March (hour 13)
    key = rows.case.str.split("|", expand=True)
    uc_name = uc.case.iloc[0]
    picks = [(uc_name, "Conventional UC", C["uc"]),
             ("FCUC load loss 1500 phi=0.0 k_em=0", "FCUC, no emulated inertia", C["fc0"]),
             ("FCUC load loss 1500 phi=0.0 k_em=4", "FCUC, 4 s emulated inertia", C["fc4"])]
    uc_e2 = next((c for c in uc.case.unique() if "phi=0.1" in c), "none")
    picks2 = [(uc_e2, "Conventional UC", C["uc"]),
              ("FCUC load loss 1500 phi=0.1 k_em=0", "FCUC, no emulated inertia", C["fc0"]),
              ("FCUC load loss 1500 phi=0.1 k_em=4", "FCUC, 4 s emulated inertia", C["fc4"])]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.4), sharey=True)
    lows = []
    for ax, ev, pk, title in [(axes[0], "E1_gen_trip", picks, "E1: 2,750 MW generator trip"),
                              (axes[1], "E2_fault_IBR_trip", picks2, "E2: fault, 10% of wind and solar trips")]:
        if ev == "E2_fault_IBR_trip":   # E2 at a 10% trip: only cases whose checks used phi = 0.1
            pk = [p for p in pk if "phi=0.1" in p[0]]
        mask = ((key[0] == d0) & (rows.hour == h0) & (rows.event == ev) & key[1].isin([p[0] for p in pk])).values
        if not mask.any():
            ax.set_visible(False); continue
        _, ts = fr.simulate(rows[mask].reset_index(drop=True), keep=np.ones(mask.sum(), bool))
        sub = rows[mask].reset_index(drop=True)
        for j in range(len(sub)):
            name = sub.case.iloc[j].split("|")[1]
            lab, col = next((l, c) for n, l, c in pk if n == name)
            ax.plot(ts.t, ts[j], color=col, lw=2, label=f"{lab} ({sub.E_MWs.iloc[j] / 1000:.0f} GW·s, {sub.dP.iloc[j]:,.0f} MW)")
        for y, txt in [(59.7, "59.7 Hz: load resources trip"), (59.3, "59.3 Hz: first load-shedding stage")]:
            ax.axhline(y, color=C["ref"], lw=0.8, ls="--"); ax.text(29.5, y + 0.01, txt, ha="right", fontsize=8)
        ax.set_title(title, loc="left", fontsize=10); ax.set_xlabel("Seconds after the event"); ax.grid(axis="y", color=C["grid"])
        if ev == "E1_gen_trip":
            ax.legend(frameon=False, fontsize=8, loc="lower right")
        else:
            ax.legend(frameon=False, fontsize=8, loc="center right", bbox_to_anchor=(1.0, 0.36))
        ax.set_xlim(0, 30)
        lows.append(float(ts.drop(columns="t").min().min()))
    axes[0].set_ylabel("System frequency, Hz"); axes[0].set_ylim(min(lows) - 0.1, 60.1)
    fig.suptitle(f"Frequency after each event at {int(h0):02d}:00 on {LABEL[d0]}, the hour of lowest inertia (no load shed)", x=0.01, ha="left", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(f"{outdir}/4_frequency_trajectories.png", dpi=150); plt.close(fig)

    # 2. hourly lowest frequency after the worse of E1 and E2 (10%)
    under = sim[sim.event.isin(["E1_gen_trip", "E2_fault_IBR_trip"])]
    worst = under.groupby(["day", "case", "hour"]).extreme_Hz.min().reset_index()
    fig, axes = plt.subplots(1, len(days), figsize=(4.4 * len(days), 4), sharey=True, squeeze=False)
    axes = axes[0]
    for ax, d in zip(axes, days):
        for case, lab, col in [(uc_e2, "Conventional UC", C["uc"]),
                               ("FCUC load loss 1500 phi=0.1 k_em=0", "FCUC, no emulated inertia", C["fc0"]),
                               ("FCUC load loss 1500 phi=0.1 k_em=4", "FCUC, 4 s emulated inertia", C["fc4"])]:
            w = worst[(worst.day == d) & (worst.case == case)]
            if w.empty:
                continue
            ax.plot(w.hour, w.extreme_Hz, color=col, lw=2, label=lab)
        ax.axhline(59.3, color=C["ref"], lw=0.8, ls="--"); ax.axhline(59.4, color=C["ref"], lw=0.8, ls=":")
        ax.set_title(LABEL[d], loc="left", fontsize=10); ax.set_xlabel("Hour"); ax.grid(axis="y", color=C["grid"])
    axes[0].set_ylabel("Lowest frequency, Hz"); axes[-1].legend(frameon=False, fontsize=8, loc="lower left")
    fig.suptitle("Lowest frequency after the worse of E1 and E2 (10% IBR trip), hour by hour. Dashed: 59.3 Hz load shedding; dotted: 59.4 Hz",
                 x=0.01, ha="left", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.92)); fig.savefig(f"{outdir}/5_hourly_nadir.png", dpi=150); plt.close(fig)

    # 3. cost of covering a 3,800 MW load loss
    res = pd.concat(pd.read_csv(f"{folder}/{d}_freq_results.csv") for d in days)
    res["day"] = res["day"].astype(str)
    fig, axes = plt.subplots(1, len(days), figsize=(4.4 * len(days), 4), sharey=True, squeeze=False)
    axes = axes[0]
    for ax, d in zip(axes, days):
        r = res[res.day == d].set_index("case"); base = r[r.index.str.startswith("UC")].cost_k.iloc[0]
        labels = ["0% trip, 0 s", "0% trip, 4 s", "10% trip, 0 s", "10% trip, 4 s"]
        x = np.arange(4)
        for j, (size, col) in enumerate([("1500", C["fc0"]), ("3800", C["fc4"])]):
            vals = [100 * (r.cost_k.get(f"FCUC load loss {size} phi={p} k_em={e}", float("nan")) / base - 1) for p in ("0.0", "0.1") for e in (0, 4)]
            b = ax.bar(x + (j - 0.5) * 0.38, vals, 0.36, color=col, label=f"Largest load loss {int(size):,} MW")
            ax.bar_label(b, labels=["" if np.isnan(v) else f"{v:.1f}" for v in vals], fontsize=7, padding=1)
        ax.set_xticks(x, labels, fontsize=8); ax.set_title(LABEL[d], loc="left", fontsize=10); ax.grid(axis="y", color=C["grid"])
    axes[0].set_ylabel("Extra daily cost vs conventional UC, %"); axes[min(1, len(axes) - 1)].legend(frameon=False, fontsize=8, loc="upper right")
    fig.suptitle("Cost of FCUC when the largest load loss is 1,500 MW or 3,800 MW (share of IBR that trips, emulated inertia)",
                 x=0.01, ha="left", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.92)); fig.savefig(f"{outdir}/6_large_load_loss_cost.png", dpi=150); plt.close(fig)
    return h, sim


if __name__ == "__main__":
    charts()
    print("done")

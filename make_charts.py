"""Hour-by-hour and summary charts for the v1.1 multi-event study."""
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DAYS = ["2025-03-06", "2025-04-05", "2025-04-07"]
LABEL = {"2025-03-06": "6 March 2025 (windy)", "2025-04-05": "5 April 2025 (windy)", "2025-04-07": "7 April 2025 (sunny, low wind)"}
C = dict(ink="#1B2A33", grid="#DDE5E8", e1="#0F6E7A", e2="#E0892B", e3="#8A9BA8", sched="#1B2A33", fc="#5B8C5A")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": C["grid"],
                     "axes.labelcolor": C["ink"], "xtick.color": C["ink"], "ytick.color": C["ink"],
                     "axes.spines.top": False, "axes.spines.right": False})

def hourly(day):
    h = pd.read_csv(f"results_v1.1/{day}_events_hourly.csv")
    h = h.rename(columns={h.columns[0]: "case"})
    return h

# ---------------------------------------------------------------- figure 1: hour by hour
fig, axes = plt.subplots(3, 2, figsize=(13, 11), sharex=True)
for i, d in enumerate(DAYS):
    h = hourly(d)
    uc = h[h.case == "UC phi=0.1"].set_index("hour")
    fc = h[h.case == "FCUC events phi=0.1 k_em=4"].set_index("hour")
    ax = axes[i, 0]
    ax.stackplot(uc.index, uc.wind, uc.solar, colors=[C["e1"], C["e2"]], alpha=0.35, labels=["Wind", "Solar"])
    ax.plot(uc.index, uc.load, color=C["ink"], lw=2, label="Demand")
    ax.set_ylabel("MW (ACTIVSg2000 scale)"); ax.set_title(LABEL[d], loc="left", fontsize=11, color=C["ink"])
    ax.grid(axis="y", color=C["grid"])
    ax = axes[i, 1]
    ax.plot(uc.index, uc.E1_gen_trip_Hreq_GWs, color=C["e1"], lw=2, ls="--", label="Needed: E1 generator trip (2,750 MW)")
    ax.plot(uc.index, uc.E2_fault_IBR_trip_Hreq_GWs, color=C["e2"], lw=2, ls="--", label="Needed: E2 fault + 10% IBR trip")
    ax.plot(uc.index, uc.E3_load_loss_Hreq_GWs, color=C["e3"], lw=1.5, ls=":", label="Needed: E3 1,500 MW load loss")
    ax.plot(uc.index, uc.H_GWs, color=C["sched"], lw=2, label="Scheduled: conventional UC")
    ax.plot(fc.index, fc.H_GWs, color=C["fc"], lw=2, label="Scheduled: FCUC, all events, k_em = 4 s")
    ax.fill_between(uc.index, uc.H_GWs, np.maximum(uc.E1_gen_trip_Hreq_GWs, uc.E2_fault_IBR_trip_Hreq_GWs),
                    where=uc.H_GWs < np.maximum(uc.E1_gen_trip_Hreq_GWs, uc.E2_fault_IBR_trip_Hreq_GWs),
                    color="#C44536", alpha=0.15, label="Shortfall under conventional UC")
    ax.set_ylabel("Inertia, GW·s"); ax.grid(axis="y", color=C["grid"])
for ax in axes[-1]:
    ax.set_xlabel("Hour of day"); ax.set_xticks(range(0, 24, 3))
fig.suptitle("Hour by hour: inertia needed for each event vs inertia scheduled (scenario B, 10% of IBR output fails to ride through)",
             fontsize=12, color=C["ink"], x=0.01, ha="left")
h1, l1 = axes[0, 0].get_legend_handles_labels(); h2, l2 = axes[0, 1].get_legend_handles_labels()
fig.legend(h1 + h2, l1 + l2, loc="lower center", bbox_to_anchor=(0.5, 0.025), ncol=3, frameon=False, fontsize=9)
fig.text(0.01, 0.005, "Needed inertia for E2 is shown at the conventional schedule's wind and solar output. E3 needs least and never binds.", fontsize=8, color=C["ink"])
fig.tight_layout(rect=(0, 0.1, 1, 0.97))
fig.savefig("charts/1_hour_by_hour.png", dpi=150)

# ---------------------------------------------------------------- figure 2: cost of ride-through failure
res = pd.concat(pd.read_csv(f"results_v1.1/{d}_events_results.csv") for d in DAYS)
res["day"] = res["day"].astype(str)
fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), sharey=True)
for ax, d in zip(axes, DAYS):
    r = res[res.day == d]
    base = r[r.case == "UC phi=0.0"].cost_k.iloc[0]
    phis = [0.0, 0.05, 0.1, 0.15]
    x = np.arange(len(phis)); wdt = 0.26
    for j, (e, col) in enumerate(zip([0, 2, 4], [C["ink"], C["e1"], C["fc"]])):
        vals = [100 * (r[r.case == f"FCUC events phi={p} k_em={e}"].cost_k.iloc[0] / base - 1) for p in phis]
        b = ax.bar(x + (j - 1) * wdt, vals, wdt, color=col, label=f"k_em = {e} s")
        ax.bar_label(b, fmt="%.1f", fontsize=7, padding=1)
    ax.set_xticks(x, [f"{int(p*100)}%" for p in phis]); ax.set_xlabel("Share of wind and solar output that fails to ride through")
    ax.set_title(LABEL[d], loc="left", fontsize=10); ax.grid(axis="y", color=C["grid"])
axes[0].set_ylabel("Extra daily cost vs conventional UC, %"); axes[0].legend(frameon=False, fontsize=8)
fig.suptitle("Cost of holding 100 GW·s-equivalent security against all three events", fontsize=12, x=0.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig("charts/2_cost_vs_ride_through.png", dpi=150)

# ---------------------------------------------------------------- figure 3: which event sets the requirement
fig, ax = plt.subplots(figsize=(9, 4))
rows = []
for d in DAYS:
    for p in [0.0, 0.05, 0.1, 0.15]:
        r = res[(res.day == d) & (res.case == f"FCUC events phi={p} k_em=0")].iloc[0]
        rows.append((f"{d[5:]}\n{int(p*100)}%", r.E1_gen_trip_hours_binding, r.E2_fault_IBR_trip_hours_binding, r.E3_load_loss_hours_binding))
lab, e1, e2, e3 = zip(*rows)
x = np.arange(len(lab))
ax.bar(x, e1, color=C["e1"], label="E1 generator trip")
ax.bar(x, e2, bottom=e1, color=C["e2"], label="E2 fault + IBR trip")
ax.bar(x, e3, bottom=np.add(e1, e2), color=C["e3"], label="E3 load loss")
ax.set_xticks(x, lab, fontsize=8); ax.set_ylabel("Hours in which the event sets the inertia needed")
ax.set_xlabel("Day (month-day) and share of IBR output failing to ride through")
ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.12)); ax.grid(axis="y", color=C["grid"])
fig.tight_layout()
fig.savefig("charts/3_binding_event.png", dpi=150)
print("done")

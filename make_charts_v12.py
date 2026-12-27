"""Version 1.2 charts, drawn from the files in results_v1.2. Usage: python make_charts_v12.py"""
import os
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DAYS = ["2025-03-06", "2025-04-05", "2025-04-07"]
LABEL = {"2025-03-06": "6 March 2025 (windy)", "2025-04-05": "5 April 2025 (windy)", "2025-04-07": "7 April 2025 (sunny, little wind)"}
BLUE, ORANGE, GREY, INK, TEAL = "#1F5A8A", "#C8641B", "#8A949B", "#1B2A33", "#1B8A7A"
FR = "all unit costs | trip+fault, frequency rule, "
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "legend.fontsize": 7.5, "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "figure.dpi": 100, "savefig.dpi": 300})


def read(folder, days, kind): return pd.concat(pd.read_csv(f"{folder}/{d}_{kind}.csv") for d in days)


def cost_by_model(folder="results_v1.2", days=DAYS):
    r = read(folder, days, "results").set_index(["day", "case"]).extra_cost_pct
    fig, axes = plt.subplots(1, len(days), figsize=(7.2, 2.9), sharey=True, layout="constrained", squeeze=False)
    mods = [("v1.1 costs", "Version 1.1\ncosts"), ("full fuel curve", "+ full fuel\ncurve"), ("all unit costs", "+ start-ups,\nrun times")]
    for ax, d in zip(axes[0], days):
        for j, (c, lab, col, h) in enumerate([("trip, inertia rule", "Generator trip only", BLUE, ""), ("trip+fault, inertia rule", "Trip and 10% fault", ORANGE, "//")]):
            v = [max(r.get((d, f"{m} | {c} | k_em=0"), np.nan), 0) for m, _ in mods]
            b = ax.bar(np.arange(3) + (j - 0.5) * 0.4, v, 0.37, color=col, hatch=h, edgecolor="white", linewidth=0.5, label=lab)
            ax.bar_label(b, [f"{x:.1f}" for x in v], padding=1.5, fontsize=7.5)
        ax.set_xticks(range(3), [m for _, m in mods]); ax.set_title(LABEL[d]); ax.tick_params(axis="x", length=0)
    axes[0][0].set_ylabel("Extra daily cost, %\n(no emulated inertia)"); axes[0][0].set_ylim(0, 50)
    fig.legend(*axes[0][0].get_legend_handles_labels(), loc="outside lower center", ncols=2)
    return fig


def measured_events(folder="results_v1.2"):
    e = pd.read_csv(f"{folder}/measured_events.csv"); o = pd.read_csv(f"{folder}/odessa_2022.csv")
    fig, ax = plt.subplots(figsize=(4.6, 3.7), layout="constrained")
    ax.plot([0, 0.45], [0, 0.45], color=GREY, lw=1, ls="--"); ax.annotate("model = measured", (0.25, 0.226), rotation=45, rotation_mode="anchor", fontsize=7.5, color="#5C666D")
    ax.scatter(e.drop_Hz, e.model_drop_Hz, s=26, color=BLUE, edgecolors="white", linewidths=0.5, label=f"{len(e)} ERCOT events, March 2022 to July 2023 (329 to 1,236 MW lost)", zorder=3)
    y = o.model_drop_Hz; ax.errorbar([o.measured_drop_Hz[0]], [y[0]], yerr=[[y[0] - y.min()], [y.max() - y[0]]], fmt="D", ms=6, color=ORANGE, capsize=3, label="Odessa, 4 June 2022 (2,519 MW lost)", zorder=3)
    ax.set_xlim(0, 0.45); ax.set_ylim(0, 0.45); ax.set_aspect("equal"); ax.set_xlabel("Measured fall in frequency, Hz"); ax.set_ylabel("Modelled fall in frequency, Hz")
    fig.legend(*ax.get_legend_handles_labels(), loc="outside lower center")
    return fig


def cost_of_fault(folder="results_v1.2", days=DAYS[:2]):
    r = read(folder, days, "results").set_index(["day", "case"]).extra_cost_pct; f = pd.read_csv(f"{folder}/frequency_check.csv").set_index(["day", "case"])
    ways = [("all unit costs | trip+fault, inertia rule", "Version 1.1 rule:\nmore inertia only"), (FR + "no battery", "Hold 59.3 Hz,\nno battery"),
            (FR + "battery up to 450 MW", "Hold 59.3 Hz,\nbattery up to 450 MW"), (FR + "battery as needed", "Hold 59.3 Hz,\nbattery as needed")]
    fig, axes = plt.subplots(1, len(days), figsize=(7.2, 3.1), sharey=True, layout="constrained", squeeze=False)
    for ax, d in zip(axes[0], days):
        for j, (k, lab, col, h) in enumerate([(0, "No emulated inertia", BLUE, ""), (4, "4 s of emulated inertia from wind", TEAL, "//")]):
            v = [max(r.get((d, f"{w} | k_em={k}"), np.nan), 0) for w, _ in ways]
            b = ax.barh(np.arange(4) + (j - 0.5) * 0.4, v, 0.37, color=col, hatch=h, edgecolor="white", linewidth=0.5, label=lab); ax.bar_label(b, [f"{x:.1f}%" for x in v], padding=2, fontsize=7.5)
        lo = min(f.E2_lowest_Hz[(d, f"{ways[0][0]} | k_em={k}")] for k in (0, 4)); ax.text(35, 0.22, f"but frequency still\nfalls to {lo:.2f} Hz", fontsize=7.5, va="center", ha="right", color="#A33B00")
        ax.set_yticks(range(4), [w for _, w in ways]); ax.set_title(LABEL[d]); ax.set_xlim(0, 36); ax.set_xlabel("Extra daily cost, %"); ax.tick_params(axis="y", length=0)
    axes[0][0].invert_yaxis(); fig.legend(*axes[0][0].get_legend_handles_labels(), loc="outside lower center", ncols=2)
    return fig


def fault_by_hour(folder="results_v1.2", days=DAYS):
    h = pd.read_csv(f"{folder}/frequency_hourly.csv"); fig, axes = plt.subplots(2, len(days), figsize=(7.2, 4.3), sharex=True, sharey="row", layout="constrained", squeeze=False, height_ratios=[1.5, 1])
    for i, d in enumerate(days):
        g = lambda c: h[(h.day == d) & (h.case == c)]
        for c, lab, col, ls in [("all unit costs | conventional", "Conventional schedule", ORANGE, "-"), ("all unit costs | trip+fault, inertia rule | k_em=0", "Version 1.1 rule (more inertia only)", GREY, "--"),
                                (FR + "battery as needed | k_em=0", "Hold 59.3 Hz, battery as needed", BLUE, "-")]:
            axes[0][i].plot(g(c).hour, g(c).E2_low_Hz, color=col, ls=ls, lw=1.6, label=lab)
        axes[0][i].axhline(59.3, color=INK, lw=0.8, ls=":"); axes[0][i].set_title(LABEL[d], fontsize=8.5)
        for k, col, ls, lab in [(0, BLUE, "-", "No emulated inertia"), (4, TEAL, "--", "4 s of emulated inertia")]:
            axes[1][i].step(g(FR + f"battery as needed | k_em={k}").hour, g(FR + f"battery as needed | k_em={k}").FFR_MW, where="mid", color=col, ls=ls, lw=1.6, label="Battery, " + lab[0].lower() + lab[1:])
        axes[1][i].axhline(450, color=INK, lw=0.8, ls="-."); axes[1][i].set_xticks([0, 6, 12, 18, 23]); axes[1][i].set_xlabel("Hour of day"); axes[1][i].set_ylim(-40, 1500)
    axes[0][0].set_ylabel("Lowest frequency after\nthe 10% fault, Hz"); axes[1][0].set_ylabel("Battery response\nscheduled, MW")
    axes[0][0].set_ylim(57.4, 59.75); axes[0][0].text(0, 59.36, "59.3 Hz: load shedding starts", fontsize=7.5, va="bottom"); one = len(days) == 1; axes[1][-1].text(0 if one else 23, 490, "450 MW: ERCOT cap", fontsize=7.5, ha="left" if one else "right", va="bottom")
    a, b = axes[0][0].get_legend_handles_labels(), axes[1][0].get_legend_handles_labels(); fig.legend(a[0] + b[0], a[1] + b[1], loc="outside lower center", ncols=2)
    return fig


CHARTS = [("7_cost_by_unit_data.png", cost_by_model), ("8_model_vs_measured_events.png", measured_events), ("9_cost_of_covering_the_fault.png", cost_of_fault), ("10_fault_hour_by_hour.png", fault_by_hour)]

if __name__ == "__main__":
    os.makedirs("charts", exist_ok=True)
    for name, f in CHARTS: fig = f(); fig.savefig(f"charts/{name}"); plt.close(fig); print(name)

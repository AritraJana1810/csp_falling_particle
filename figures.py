"""Figures for the report and slides (PNG, 200 dpi). Palette: validated reference
categorical order (blue, orange, aqua) on white; gas shown in neutral gray."""
import json, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import thermal
from params import P

R = json.load(open(os.path.join(HERE, "results", "results.json")))
FIG = os.path.join(HERE, "figures")
os.makedirs(FIG, exist_ok=True)
BLUE, ORANGE, AQUA, GRAY = "#257de0", "#f47230", "#00b894", "#9a9a9a"
TXT, TXT2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"text.usetex": False, "font.size": 10, "axes.edgecolor": "#bbbbbb", "axes.labelcolor": TXT,
                     "xtick.color": TXT2, "ytick.color": TXT2, "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False})


def save(fig, name):
    fig.savefig(os.path.join(FIG, name), dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)


# ---------- 1. cost vs solar fraction, and abatement cost ----------
sf = sorted([v for k, v in R.items() if k.startswith("sf_") and "error" not in v],
            key=lambda o: o["solar_frac_total"])
gas = R["baseline_econ"]
x = [0] + [o["solar_frac_total"] * 100 for o in sf]
y = [gas["lcoh_total"]] + [o["lcoh_total"] for o in sf]
abat = [(o["annual_cost"] - o["gas_only_cost"]) / (o["co2_gas_only_t"] - o["co2_t"]) for o in sf]
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
ax[0].plot(x, y, "-o", color=BLUE, lw=2, ms=6)
ax[0].axhline(gas["gas_only_lcoh"], color=GRAY, lw=1.2, ls="--")
ax[0].text(1, gas["gas_only_lcoh"] + 0.8, f"gas only \\${gas['gas_only_lcoh']:.2f}/MWh", color=TXT2)
ax[0].set_xlabel("Solar share of total cracker heat (%)")
ax[0].set_ylabel(r"System cost of heat (\$ per MWh-th)")
ax[0].set_title("Cost of heat vs. required solar share", loc="left", color=TXT)
ax[0].set_ylim(0, None)
ax[1].plot([o["solar_frac_total"] * 100 for o in sf], abat, "-o", color=ORANGE, lw=2, ms=6)
ax[1].set_xlabel("Solar share of total cracker heat (%)")
ax[1].set_ylabel(r"Abatement cost (\$ per t CO₂)")
ax[1].set_title("Cost per tonne of CO₂ avoided", loc="left", color=TXT)
ax[1].set_ylim(0, None)
save(fig, "fig1_cost_vs_solar_share.png")

# ---------- 2. design-case dispatch, summer and winter week ----------
h = pd.read_csv(os.path.join(HERE, "results", "design_hourly.csv"))
h.index = pd.date_range("2023-01-01", periods=8760, freq="h")
h["solar"] = P["eta_hx"] * h.q_dis
fig, axes = plt.subplots(2, 2, figsize=(11, 5.6), sharex="col",
                         gridspec_kw=dict(height_ratios=[1.3, 1]))
for j, (start, label) in enumerate([("2023-06-18", "June week"), ("2023-12-17", "December week")]):
    wk = h.loc[start: pd.Timestamp(start) + pd.Timedelta(days=7)]
    a = axes[0, j]
    a.stackplot(wk.index, wk.solar, wk.gas, colors=[BLUE, GRAY], labels=["Solar (particles)", "Natural gas"],
                edgecolor="white", linewidth=0.5)
    a.plot(wk.index, wk.demand_csp, color=TXT, lw=1, ls=":", label="Preheat duty (particle-servable)")
    a.set_ylabel("Heat to process (MW)")
    a.set_title(label, loc="left", color=TXT)
    b = axes[1, j]
    b.plot(wk.index, wk.q_rec, color=ORANGE, lw=1.6, label="Receiver output")
    b.plot(wk.index, wk.e / 10, color=AQUA, lw=1.6, label="Hot storage (MWh / 10)")
    b.set_ylabel("MW  |  MWh/10")
    import matplotlib.dates as mdates
    b.xaxis.set_major_formatter(mdates.DateFormatter("%b %d"))
axes[0, 0].legend(loc="upper left", ncol=3, bbox_to_anchor=(0, 1.32))
axes[1, 0].legend(loc="upper left", ncol=2, bbox_to_anchor=(0, 1.22))
save(fig, "fig2_dispatch_weeks.png")

# ---------- 3. monthly supply ----------
mo = h[["solar", "gas"]].resample("MS").sum() / 1000
fig, ax = plt.subplots(figsize=(8, 3.6))
idx = np.arange(12)
ax.bar(idx, mo.solar, color=BLUE, width=0.75, label="Solar (particles)")
ax.bar(idx, mo.gas, bottom=mo.solar, color=GRAY, width=0.75, label="Natural gas",
       edgecolor="white", linewidth=2)
ax.set_xticks(idx, mo.index.strftime("%b"))
ax.set_ylabel("Heat delivered (GWh-th)")
ax.set_title(f"Design case: monthly heat supply ({R['design']['solar_frac_total']:.0%} solar)",
             loc="left", color=TXT)
ax.legend(loc="upper left", ncol=2, bbox_to_anchor=(0, 1.0))
ax.set_ylim(0, mo.sum(axis=1).max() * 1.2)
save(fig, "fig3_monthly_supply.png")

# ---------- 4. tornado on CSP cost of heat ----------
base = R["design"]["csp_lcoh"]
labels = {
    "c_hel": ("Heliostat cost", "$50 / $127 per m²"),
    "c_hx_quad": ("HX cost correlation", "flat $1,000/m² / sCO2 form"),
    "U_hx": ("HX U-value", "300 / 50 W/m²K"),
    "tower_fixed": ("Tower base cost", "$1.5M / $4.5M"),
    "c_fpr_per_m2": ("Receiver cost", "±50%"),
    "crf": ("Capital recovery factor", "0.081 / 0.110"),
    "rec_corr": ("Receiver type", "multistage / free-fall"),
    "c_particle": ("Particle cost", "$0.5 / $2 per kg"),
    "c_bin": ("Storage bin cost", "±50%"),
    "dT_min": ("HX approach ΔT", "25 / 100 K"),
    "elec_price": ("Electricity price", "$40 / $100 per MWh"),
    "fom_frac": ("Fixed O&M", "0.7% / 2% of capex"),
    "helio_size_m": ("Heliostat size", "6 m / 12.2 m"),
}
rows = []
for key, (lab, rng) in labels.items():
    lo = R.get(f"sens_{key}_lo", {}).get("csp_lcoh", base) or base
    hi = R.get(f"sens_{key}_hi", {}).get("csp_lcoh", base) or base
    rows.append((lab, rng, lo - base, hi - base))
rows.sort(key=lambda r: max(abs(r[2]), abs(r[3])))
fig, ax = plt.subplots(figsize=(8.5, 5))
for i, (lab, rng, dl, dh) in enumerate(rows):
    ax.barh(i, dl, color=AQUA, height=0.6, edgecolor="white", linewidth=1)
    ax.barh(i, dh, color=ORANGE, height=0.6, edgecolor="white", linewidth=1)
ax.set_yticks(range(len(rows)), [f"{r[0]}\n({r[1].replace('$', chr(92) + '$')})" for r in rows], fontsize=8)
ax.axvline(0, color=TXT, lw=1)
ax.set_xlabel(f"Change in solar cost of heat (\\$ per MWh-th) from \\${base:.1f}")
ax.set_title("Sensitivity of the solar cost of heat (design case, 30% solar)", loc="left", color=TXT)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=AQUA, label="first value in brackets"),
                   Patch(color=ORANGE, label="second value in brackets")], loc="lower right")
save(fig, "fig4_tornado.png")

# ---------- 5. installed cost breakdown ----------
cb = R["design"]["cost_breakdown_direct"]
names = {"tower": "Tower", "hx": "Particle-to-process HX", "field": "Heliostats, site, land, receiver",
         "storage": "Particles + storage bins", "receiver_lift": "Receiver lift"}
items = sorted(cb.items(), key=lambda kv: kv[1])
fig, ax = plt.subplots(figsize=(7.5, 3))
ax.barh([names[k] for k, _ in items], [v / 1e6 for _, v in items], color=BLUE, height=0.6)
for i, (_, v) in enumerate(items):
    ax.text(v / 1e6 + 0.05, i, f"\\${v/1e6:.2f}M", va="center", color=TXT, fontsize=9)
ax.set_xlabel(r"Direct capital cost (M\$, before 19% contingency + construction)")
ax.set_title(f"Design case direct cost: \\${sum(cb.values())/1e6:.1f}M", loc="left", color=TXT)
ax.set_xlim(0, max(cb.values()) / 1e6 * 1.25)
save(fig, "fig5_cost_breakdown.png")

# ---------- 6. temperature-heat diagram for the preheat exchanger ----------
d = R["design"]
Th, Tc = d["T_hot"], d["T_cold"]
Tp = np.linspace(60, 650, 400)
qc = thermal.preheat_cold_composite(Tp) / 1000
Q = thermal.Q_PREHEAT_KW / 1000
fig, ax = plt.subplots(figsize=(7, 4))
ax.plot(qc, Tp, color=BLUE, lw=2, label="Process: ethane + dilution steam (60/180 → 650 °C)")
ax.plot([0, Q], [Tc, Th], color=ORANGE, lw=2, label=f"Particles: {Th:.0f} → {Tc:.0f} °C")
ax.axhline(850, color=GRAY, ls="--", lw=1)
ax.text(0.05, 860, "Radiant section needs heat above 850 °C (coil outlet), out of reach at 800 °C",
        color=TXT2, fontsize=8)
ax.set_xlabel("Cumulative heat duty (MW)")
ax.set_ylabel("Temperature (°C)")
ax.set_title(f"Preheat exchanger, counterflow, ΔT$_{{min}}$ = {P['dT_min']:.0f} K", loc="left", color=TXT)
ax.legend(loc="lower right", fontsize=8)
ax.set_ylim(0, 950)
save(fig, "fig6_temperature_heat.png")
print("figures written to", FIG)

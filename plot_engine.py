"""
Plots for the AeroEngine model:
    - Total temperature and total pressure at each station
    - Bar chart of efficiencies at different operating conditions
    - Bar chart of thrust at different operating conditions
"""

import numpy as np
import matplotlib.pyplot as plt
from Aero_Engine import AeroEngine as ae

# Operating conditions: label, Mach, altitude [m], mode
conditions = [
    dict(label="Dry, M0.9, 11 km", M=0.9, mode="Dry"),
    dict(label="Wet, M0.9, 11 km", M=0.9, mode="Wet"),
    dict(label="Wet, M2.0, 11 km", M=2.0, mode="Wet"),
]

# Cycle parameters
p0=0.22631e5
T0=216
BPR = 0.36
m_corr = 110

fan_PR = 3
hpc_PR = 32 / 3
comp_eta = 0.85

TIT = 1700
CC_PR = 0.95
CC_eta = 0.99
LHV = 43e6

turb_eta = 0.87
mech_eta = 0.99

AB_PR_dry = 0.97
AB_PR_wet = 0.94
AB_T = 2200
AB_eta = 0.97

noz_eta_dry = 0.98
noz_eta_wet = 0.96

stations = [
    ("0", "T00", "p00"),
    ("02", "T02", "p02"),
    ("021", "T021", "p021"),
    ("03", "T03", "p03"),
    ("04", "T04", "p04"),
    ("045", "T045", "p045"),
    ("05", "T05", "p05"),
    ("06", "T06", "p06"),
    ("07", "T07", "p07"),
    ("08", "T08", "p08")
]

efficiencies = [
    ("Combustion", "eta_comb_eff"),
    ("Thermodynamic", "eta_thdy"),
    ("Jet", "eta_jet"),
    ("Thermal", "eta_th"),
    ("Propulsive", "eta_prop"),
    ("Overall", "eta_tot")
]

# Function to run engine for specified operating condition
def run_engine(M, mode):
    e = ae(M, p0, T0, BPR, m_corr, mode)
    e.inlet()
    e.fan(fan_PR, comp_eta)
    e.HPC(hpc_PR, comp_eta)
    e.CC(TIT, CC_PR, CC_eta, LHV)
    e.HPT(turb_eta, mech_eta)
    e.LPT(turb_eta, mech_eta)
    e.mixer()
    if mode == "Wet":
        e.AB(AB_PR_wet, AB_T, AB_eta, LHV)
        e.nozzle(noz_eta_wet)
    else:
        e.AB(AB_PR_dry)
        e.nozzle(noz_eta_dry)
    e.efficiencies()
    return e


# Run all conditions
engines = [run_engine(c["M"], c["mode"]) for c in conditions]
labels = [c["label"] for c in conditions]
colors = plt.cm.tab10(np.arange(len(conditions)))

# Plot total temperature and pressure at each station
fig1, (axT, axP) = plt.subplots(1, 2, figsize=(13, 5))
x = np.arange(len(stations))
names = [s[0] for s in stations]

for e, lab, col, c in zip(engines, labels, colors, conditions):
    ls = "-" if c["mode"] == "Dry" else "--"
    Ts = [getattr(e, s[1]) for s in stations]
    ps = [getattr(e, s[2]) for s in stations]
    axT.plot(x, Ts, ls, marker="o", color=col, label=lab)
    axP.plot(x, ps, ls, marker="o", color=col, label=lab)

for ax, ylabel in ((axT, "Total Temperature [K]"), (axP, "Total Pressure [Pa]")):
    ax.set_xticks(x)
    ax.set_xticklabels(names)
    ax.set_xlabel("Station")
    ax.set_ylabel(ylabel)
    ax.grid(alpha=0.5)
axP.set_yscale("log")
axT.legend(fontsize=8)
fig1.tight_layout()
fig1.savefig("Diagrams/station_conditions.png", dpi=300)

# Plot bar chart of efficiencies
fig2, ax2 = plt.subplots(figsize=(12, 8))
n_cond = len(engines)
width = 0.8 / n_cond
xe = np.arange(len(efficiencies))

for i, (e, lab, col) in enumerate(zip(engines, labels, colors)):
    vals = [getattr(e, attr) for _, attr in efficiencies]
    bars = ax2.bar(xe + (i - (n_cond - 1) / 2) * width, vals, width,
                  color=col, label=lab)
    ax2.bar_label(bars, fmt="%.3f", fontsize=7, padding=2)

ax2.set_xticks(xe)
ax2.set_xticklabels([n for n, _ in efficiencies])
ax2.set_ylabel("Efficiency [-]")
ax2.set_ylim(0, 1.1)
ax2.grid(axis="y", alpha=0.5)
ax2.legend(fontsize=8, loc=1)
fig2.tight_layout()
fig2.savefig("Diagrams/efficiencies.png", dpi=300)

# Plot bar charts of thrust at different conditions, as well as mass flow-specific thrust
fig3, (axF, axS) = plt.subplots(1, 2, figsize=(12, 5))
xc = np.arange(n_cond)

thrust_kN = [e.thrust / 1e3 for e in engines]
thrust_sp = [e.thrust_sp for e in engines]

for ax, vals, ylabel, fmt in (
    (axF, thrust_kN, "Net Thrust [kN]", "%.1f"),
    (axS, thrust_sp, "Specific Thrust [Ns/kg]", "%.0f"),
):
    bars = ax.bar(xc, vals, color=colors)
    ax.bar_label(bars, fmt=fmt, fontsize=8, padding=2)
    ax.set_xticks(xc)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel(ylabel)
    ax.set_ylim(0, 1.12 * max(vals))
    ax.grid(axis="y", alpha=0.3)

fig3.tight_layout()
fig3.savefig("Diagrams/thrust.png", dpi=300)

# plt.show()
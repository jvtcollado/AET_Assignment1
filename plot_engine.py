"""
Plots for the AeroEngine model:
    - Total temperature and total pressure at each station
    - Bar chart of efficiencies at different operating conditions
    - Bar chart of thrust at different operating conditions
"""

import numpy as np
import matplotlib.pyplot as plt
from Aero_Engine import AeroEngine as ae

plt.rcParams.update({
    "font.size": 16,
    "axes.labelsize": 16,
    "xtick.labelsize": 16,
    "ytick.labelsize": 16,
    "legend.fontsize": 16,
})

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
    ("Total", "eta_tot")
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
fig1, axT = plt.subplots(figsize=(12, 8))
x = np.arange(len(stations))
names = [s[0] for s in stations]

for e, lab, col, c in zip(engines, labels, colors, conditions):
    ls = "-" if c["mode"] == "Dry" else "--"
    Ts = [getattr(e, s[1]) for s in stations]
    axT.plot(x, Ts, ls, marker="o", color=col, label=lab)

axT.set_xticks(x)
axT.set_xticklabels(names)
axT.set_xlabel("Station")
axT.set_ylabel("Total Temperature [K]")
axT.grid(alpha=0.5)
axT.legend()
fig1.tight_layout()
fig1.savefig("Diagrams/total_temperature.png", dpi=300)

fig2, axP = plt.subplots(figsize=(12, 8))
x = np.arange(len(stations))
names = [s[0] for s in stations]

for e, lab, col, c in zip(engines, labels, colors, conditions):
    ls = "-" if c["mode"] == "Dry" else "--"
    ps = [getattr(e, s[2]) for s in stations]
    axP.plot(x, ps, ls, marker="o", color=col, label=lab)

axP.set_xticks(x)
axP.set_xticklabels(names)
axP.set_xlabel("Station")
axP.set_ylabel("Total Pressure [Pa]")
axP.grid(alpha=0.5)
axP.set_yscale("log")
axP.legend()
fig2.tight_layout()
fig2.savefig("Diagrams/total_pressure.png", dpi=300)

# Plot bar chart of efficiencies
fig3, axE = plt.subplots(figsize=(12, 8))
n_cond = len(engines)
width = 0.8 / n_cond
xe = np.arange(len(efficiencies))

for i, (e, lab, col) in enumerate(zip(engines, labels, colors)):
    vals = [getattr(e, attr) for _, attr in efficiencies]
    bars = axE.bar(xe + (i - (n_cond - 1) / 2) * width, vals, width,
                  color=col, label=lab)
    axE.bar_label(bars, fmt="%.3f", fontsize=10, padding=2)

axE.set_xticks(xe)
axE.set_xticklabels([n for n, _ in efficiencies])
axE.set_ylabel("Efficiency [-]")
axE.set_ylim(0, 1.1)
axE.grid(axis="y", alpha=0.5)
axE.legend(loc=1)
fig3.tight_layout()
fig3.savefig("Diagrams/efficiencies.png", dpi=300)

# Plot bar charts of thrust at different conditions, as well as mass flow-specific thrust
fig4, axF = plt.subplots(figsize=(12, 8))
xc = np.arange(n_cond)
thrust = [e.thrust / 1e3 for e in engines]

barsF = axF.bar(xc, thrust, color=colors)
axF.bar_label(barsF, fmt="%.1f", padding=2)
axF.set_xticks(xc)
axF.set_xticklabels(labels)
axF.set_ylabel("Net Thrust [kN]")
axF.set_ylim(0, 1.12 * max(thrust))
axF.grid(axis="y", alpha=0.5)
fig4.tight_layout()
fig4.savefig("Diagrams/thrust.png", dpi=300)

fig5, axS = plt.subplots(figsize=(12, 8))
thrust_sp = [e.thrust_sp for e in engines]

barsS = axS.bar(xc, thrust_sp, color=colors)
axS.bar_label(barsS, fmt="%.0f", padding=2)
axS.set_xticks(xc)
axS.set_xticklabels(labels)
axS.set_ylabel("Specific Thrust [Ns/kg]")
axS.set_ylim(0, 1.12 * max(thrust_sp))
axS.grid(axis="y", alpha=0.5)
fig5.tight_layout()
fig5.savefig("Diagrams/thrust_sp.png", dpi=300)

# plt.show()
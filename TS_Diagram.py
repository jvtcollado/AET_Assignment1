"""
Plots the values computed in Aero_Engine.py in a T-s diagram.
"""

import matplotlib.pyplot as plt
import numpy as np
import Aero_Engine as ae
from pathlib import Path

# Loop over the three different modes: Dry, Wet, and Wet at M = 2.0.
cases = [(0.9, 'Dry', 'Dry Mode at M = 0.9'), (0.9, 'Wet', 'Wet Mode at M = 0.9'), (2.0, 'Wet', 'Wet Mode at M = 2.0')]

def entropyCompExp(sref, T0, T0ref, p0, p0ref, cp, k):
    R = cp* (1 - 1/k)
    if T0 > T0ref and p0 > p0ref:
     
        return sref + cp*np.log(T0/T0ref) - R * np.log(p0/p0ref)
    else:
        return sref + cp*np.log(T0/T0ref)

def totalTempCompExp(s , smax , sref, T0, T0ref):
    dT0ds = (T0 - T0ref) / (smax - sref)
    return T0ref + dT0ds * (s - sref)

def entropyIsobar(sref, T0, T0ref, cp):
    return sref + cp*np.log(T0/T0ref)

def totalTempIsobar(s , smax , sref, T0, T0ref, cp):
    return T0ref * np.exp((s - sref)/cp)


fig, axs = plt.subplots(1, 3, figsize=(12, 4))
for ax, (M, mode, title) in zip(axs, cases):
    print(mode, M, title)

    # Initialise the AeroEngine class
    a = ae.AeroEngine(M=M, p=0.22631e5, T=216, BPR=0.36, m_corr=110, mode=mode)

    # 1. Compute the mode-independent parts of the cycle
    a.inlet()
    a.fan(PR=3, eta_is=0.85)
    a.HPC(PR=32/3, eta_is=0.85)
    a.CC(TIT=1700, PR=0.95, eta_comb=0.99, LHV=43e6)
    a.HPT(eta_is=0.87, eta_m=0.99)
    a.LPT(eta_is=0.87, eta_m=0.99)
    a.mixer()

    # 2. Compute mode-dependent parts of the cycle
    if mode == 'Wet':
        a.AB(PR=0.94, T_AB=2200, eta_comb=0.97, LHV=43e6)
        a.nozzle(eta_is=0.96)
    elif mode == 'Dry':
        a.AB(PR=0.97)
        a.nozzle(eta_is=0.98)

    # 3. Compute the cycle efficiencies
    a.efficiencies()

    # 4. Compute the entropy values
    s0 = 0
    s2 = entropyCompExp(s0, a.T02, a.T0, a.p02, a.p0, a.cp_a, a.k_a)
    s21 = entropyCompExp(s2, a.T021, a.T02, a.p021, a.p02, a.cp_a, a.k_a)
    s3 = entropyCompExp(s21, a.T03, a.T021, a.p03, a.p021, a.cp_a, a.k_a)
    s4 = entropyIsobar(s3, a.T04, a.T03, a.cp_g)  # TODO Remember that it's two isobars for this curve.
    s45 = entropyCompExp(s4, a.T045, a.T04, a.p045, a.p04, a.cp_g, a.k_g) 
    s5 = entropyCompExp(s45, a.T05, a.T045, a.p05, a.p045, a.cp_g, a.k_g)
    s6 = entropyCompExp(s5, a.T06, a.T05, a.p06, a.p05, a.cp_g, a.k_g)
    s7 = entropyIsobar(s6, a.T07, a.T06, a.cp_g)  # TODO Remember that it's two isobars for this curve.
    # s8 = ...  # TODO Figure out which pressures and temperatures to use
    print(f"Entropy values: s0 = {s0:.2f}, s2 = {s2:.2f}, s21 = {s21:.2f}, s3 = {s3:.2f}, s4 = {s4:.2f}, s45 = {s45:.2f}, s5 = {s5:.2f}, s6 = {s6:.2f}, s7 = {s7:.2f}")
    # 5. Construct the compression, isobars, and expansion lines
    #TODO: WRITE A FUNCTION TO CONSTRUC COMPRESSION AND EXPANSION LINES
    s0to2 = np.arange(s0, s2, 0.01)
    T0to2 = totalTempCompExp(s0to2, s2, s0, a.T02, a.T0)
    
    s2to21 = np.arange(s2, s21, 0.01)
    T2to21 = totalTempCompExp(s2to21, s21, s2, a.T021, a.T02)

    s21to3 = np.arange(s21, s3, 0.01)
    T21to3 = totalTempCompExp(s21to3, s3, s21, a.T03, a.T021)

    s3to4 = np.arange(s3, s4, 0.01)
    T3to4 = totalTempIsobar(s3to4, s4, s3, a.T04, a.T03, a.cp_g)

    s4to45 = np.arange(s4, s45, 0.01)
    T4to45 = totalTempCompExp(s4to45, s45, s4, a.T045, a.T04)

    s45to5 = np.arange(s45, s5, 0.01)
    T45to5 = totalTempCompExp(s45to5, s5, s45, a.T05, a.T045)

    s5to6 = np.arange(s5, s6, 0.01)
    T5to6 = totalTempCompExp(s5to6, s6, s5, a.T06, a.T05)

    s6to7 = np.arange(s6, s7, 0.01)
    T6to7 = totalTempIsobar(s6to7, s7, s6, a.T07, a.T06, a.cp_g)

    print(f"Entropy Vectors: s0to2 = {s0to2}, s2to21 = {s2to21}, s21to3 = {s21to3}, s3to4 = {s3to4}, s4to45 = {s4to45}, s45to5 = {s45to5}, s5to6 = {s5to6}, s6to7 = {s6to7}")
    # 7to8 = np.arange(s7, s8, 0.01)
    # T7to8 = totalTempIsobar(s7to8, s8, s7, a.T08, a.T07, a.cp_g)

    T_compression = [T0to2, T2to21, T21to3]
    s_compression =[s0to2, s2to21, s21to3] 
    T_isobar_cc = [T3to4]
    s_isobar_cc = [s3to4]
    T_expansion_preab = [T3to4, T4to45, T45to5, T5to6]
    s_expansion_preab = [s3to4, s4to45, s45to5, s5to6] 
    T_isobar_ab = [T6to7]
    s_isobar_ab = [s6to7]
    # T_expansion_postab = [T7to8] # TODO Figure out which pressures and temperatures to use
    # s_expansion_postab = [s7to8]  # TODO Figure out which pressures and temperatures to use

    T = np.concatenate([T_compression, T_isobar_cc, T_expansion_preab, T_isobar_ab])
    s = np.concatenate([s_compression, s_isobar_cc, s_expansion_preab, s_isobar_ab])

    #TODO Uncomment when I've figured out the correct pressures and temperatures to use for the post-afterburner expansion
    # T = np.concatenate([T_compression, T_isobar_cc, T_expansion_preab, T_isobar_ab, T_expansion_postab])
    # s = np.concatenate([s_compression, s_isobar_cc, s_expansion_preab, s_isobar_ab, s_expansion_postab])

    # 7. Assemble the T-s diagram
    ax.set_title(title)
    ax.set_xlabel('Entropy, s [J/(kgK)]')
    ax.set_ylabel('Temperature, T [K]')
    ax.plot(s, T, 'k-')
    ax.grid(True)

plot_dir = Path(f'Diagrams')
plot_dir.mkdir(exist_ok=True)
fig.tight_layout()
fig.savefig(plot_dir / 'T_s_diagram.png', dpi=300)
    



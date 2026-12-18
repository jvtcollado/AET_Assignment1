"""
TS_Diagram.py: Plots the values computed in Aero_Engine.py in a T-s diagram.
"""

import matplotlib.pyplot as plt
import numpy as np
import Aero_Engine as ae
from pathlib import Path

# Function: Compute the mode-independent parts of the cycle
def cycleValuesModeIndependent():
    a.inlet()
    a.fan(PR=3, eta_is=0.85)
    a.HPC(PR=32/3, eta_is=0.85)
    a.CC(TIT=1700, PR=0.95, eta_comb=0.99, LHV=43e6)
    a.HPT(eta_is=0.87, eta_m=0.99)
    a.LPT(eta_is=0.87, eta_m=0.99)
    a.mixer()

# Function: Compute mode-dependent parts of the cycle
def cycleValuesModeDependent(mode):
    if mode == 'Wet':
            a.AB(PR=0.94, T_AB=2200, eta_comb=0.97, LHV=43e6)
            a.nozzle(eta_is=0.96)
    elif mode == 'Dry':
        a.AB(PR=0.97)
        a.nozzle(eta_is=0.98)

# Function: Calculate the entropy change for a compression or expansion
def entropyCompExp(sref, T0, T0ref, p0, p0ref, cp, k):
    R = cp * (1 - 1/k)
    print(f"T0/T0ref: {T0/T0ref}, p0/p0ref: {p0/p0ref}")
    return sref + cp*np.log(T0/T0ref) - R * np.log(p0/p0ref)

# Function: Define the curve for the total temperature as a function of entropy for a compression or expansion
def totalTempCompExp(s , smax , sref, T0, T0ref):
    dT0ds = (T0 - T0ref) / (smax - sref)
    return T0ref + dT0ds * (s - sref)

# Function: Calculate the entropy change for an isobaric process (combustion/afterburning)
def entropyIsobar(sref, T0, T0ref, cp):
    return sref + cp*np.log(T0/T0ref)

# Function: Define the curve of an isobar as a function of entropy (ideal combustion)
def totalTempIsobar(s , smax , sref, T0, T0ref, cp):
    return T0ref * np.exp((s - sref)/cp)

# Function: Define the curve of an isobar as a function of entropy (real combustion)
def totalTempIsobarReal(s , smax , sref, T0, T0ref, cp):
    return T0 * np.exp((s - smax)/cp)

#----------------------------------------------------------------------------------
#--------------------FUNCTIONS ABOVE // CODE BELOW---------------------------------
#----------------------------------------------------------------------------------

# Loop over the three different modes: Dry, Wet, and Wet at M = 2.0.
cases = [(0.9, 'Dry', 'Dry Mode at M = 0.9'), (0.9, 'Wet', 'Wet Mode at M = 0.9'), (2.0, 'Wet', 'Wet Mode at M = 2.0')]

i=0
for M, mode, title in cases:
    
    fig, ax = plt.subplots(figsize=(5, 4))
    print(mode, M, title)

    # 0.1 Initialise the AeroEngine class
    a = ae.AeroEngine(M=M, p=0.22631e5, T=216, BPR=0.36, m_corr=110, mode=mode)

    # 1. Compute temperatures and pressures using Aero_Engine.py
    cycleValuesModeIndependent()
    cycleValuesModeDependent(mode)

    # 2. Compute the entropy values
    s0 = 0
    s2 = entropyCompExp(s0, a.T02, a.T0, a.p02, a.p0, a.cp_a, a.k_a) 
    s21 = entropyCompExp(s2, a.T021, a.T02, a.p021, a.p02, a.cp_a, a.k_a)  # Fan outlet / Bypass flow
    s3 = entropyCompExp(s21, a.T03, a.T021, a.p03, a.p021, a.cp_a, a.k_a)
    s4_ideal = entropyIsobar(s3, a.T04, a.T03, a.cp_g)  
    s4_real = s4_ideal - a.R_g * np.log(a.p04 / a.p03)  
    s45 = entropyCompExp(s4_real, a.T045, a.T04, a.p045, a.p04, a.cp_g, a.k_g) 
    s5 = entropyCompExp(s45, a.T05, a.T045, a.p05, a.p045, a.cp_g, a.k_g)  # Core flow after LPT
    s6 = (a.m4 * s5 + a.mb * s21) / (a.m6)      # s6 < s5 because it is the mass-flow average of s5 and s021, where s021 < s5.
    s7_ideal = entropyIsobar(s6, a.T07, a.T06, a.cp_g)  # Ideal combustion in the T-s diagram
    s7_real = s7_ideal - a.R_g * np.log(a.p07 / a.p06)  # Real combustion in the T-s diagram
    if mode == 'Wet':
        s8 = entropyCompExp(s7_real, a.T8, a.T07, a.p8, a.p07, a.cp_g, a.k_g)
    elif mode == 'Dry':
        s8 = entropyCompExp(s6, a.T8, a.T06, a.p8, a.p06, a.cp_g, a.k_g)

    print(f"Entropy values {title}: s0 = {s0:.2f}, s2 = {s2:.2f}, s21 = {s21:.2f}, s3 = {s3:.2f}, s4_ideal = {s4_ideal:.2f}, s4_real = {s4_real:.2f}, s45 = {s45:.2f}, s5 = {s5:.2f}, s6 = {s6:.2f}, s7_ideal = {s7_ideal:.2f}, s7_real = {s7_real:.2f}, s8 = {s8}")
    
    # 3. Construct the compression, isobars, and expansion lines and plot them

    # Freestream to fan exit (Compression curve)
    s0to2 = np.linspace(s0, s2, 100)
    T0to2 = totalTempCompExp(s0to2, s2, s0, a.T02, a.T0)
    ax.plot(s0to2, T0to2, 'g-', linewidth=0.7, label='Expansion or Compression')

    # Fan exit to LPC exit (Compression curve)
    s2to21 = np.linspace(s2, s21, 100)
    T2to21 = totalTempCompExp(s2to21, s21, s2, a.T021, a.T02)
    ax.plot(s2to21, T2to21, 'g-', linewidth=0.7)

    # LPC exit to HPC exit (Compression curve)
    s21to3 = np.linspace(s21, s3, 100)
    T21to3 = totalTempCompExp(s21to3, s3, s21, a.T03, a.T021)
    ax.plot(s21to3, T21to3, 'g-', linewidth=0.7)

    # HPC exit to CC exit (Two isobaric curves)
    # REAL ISOBARIC CURVE: HPC exit to CC exit
    s3to4_ideal = np.linspace(s3, s4_ideal, 100)
    T3to4_ideal = totalTempIsobar(s3to4_ideal, s4_ideal, s3, a.T04, a.T03, a.cp_g)
    ax.plot(s3to4_ideal, T3to4_ideal, 'b--', linewidth=0.7, label='Ideal Combustion')
    # IDEAL ISOBARIC CURVE: HPC exit to CC exit
    s3to4_real = np.linspace(s4_real/2, s4_real, 100)
    T3to4_real = totalTempIsobarReal(s3to4_real, s4_real, s3, a.T04, a.T03, a.cp_g)
    ax.plot(s3to4_real, T3to4_real, color ='tab:orange', linestyle='-', linewidth=0.7, label='Real Combustion')

    # CC exit to HPT exit
    s4to45 = np.linspace(s4_real, s45, 100)
    T4to45 = totalTempCompExp(s4to45, s45, s4_real, a.T045, a.T04)
    ax.plot(s4to45, T4to45, 'g-', linewidth=0.7)

    # HPT exit to LPT exit
    s45to5 = np.linspace(s45, s5, 100)
    T45to5 = totalTempCompExp(s45to5, s5, s45, a.T05, a.T045)
    ax.plot(s45to5, T45to5, 'g-', linewidth=0.7)

    # LPT exit to mixer exit
    s5to6 = np.linspace(s5, s6, 100)
    T5to6 = totalTempCompExp(s5to6, s6, s5, a.T06, a.T05)
    ax.plot(s5to6, T5to6, 'g-', linewidth=0.7)
    #ax.plot(s5to6, T5to6, 'g-', linewidth=0.7)

    # Mixer exit to afterburner exit (Two isobaric curves)
    # IDEAL ISOBARIC CURVE: Mixer exit to afterburner exit
    if mode == 'Wet':
        s6to7_ideal = np.linspace(s6, s7_ideal, 100)
        T6to7_ideal = totalTempIsobar(s6to7_ideal, s7_ideal, s6, a.T07, a.T06, a.cp_g)
        ax.plot(s6to7_ideal, T6to7_ideal, 'b--', linewidth=0.7)
        # REAL ISOBARIC CURVE: Mixer exit to afterburner exit
        s6to7_real = np.linspace((s7_real + s6) / 2, s7_real, 100)
        T6to7_real = totalTempIsobarReal(s6to7_real, s7_real, s6, a.T07, a.T06, a.cp_g) 
        ax.plot(s6to7_real, T6to7_real, color ='tab:orange', linestyle='-', linewidth=0.7)

    # Afterburner exit to nozzle
    if mode == 'Wet':
        s7to8 = np.linspace(s7_real, s8, 100)
        T7toT8 = totalTempCompExp(s7to8, s8, s7_real, a.T8, a.T07)
    elif mode == 'Dry':
        s7to8 = np.linspace(s6, s8, 100)
        T7toT8 = totalTempCompExp(s7to8, s8, s6, a.T8, a.T06)
    ax.plot(s7to8, T7toT8, 'g-', linewidth=0.7)

    # 4. Plot Station Numbers
    stations = {
        '0': (s0, a.T0),
        '2': (s2, a.T02),
        '21': (s21, a.T021),
        '3': (s3, a.T03),
        '4': (s4_real, a.T04),
        '45': (s45, a.T045),
        '5': (s5, a.T05),
        '6': (s6, a.T06),
        '7': (s7_real, a.T07),
        '8': (s8, a.T8)
    }

    # Label placement per station: (x offset [pt], y offset [pt], horizontal alignment, vertical alignment).
    label_pos = {
        '0':  ( 4, -1, 'left',  'top'),     # below-right, away from station 2
        '2':  (-4,  1, 'right', 'bottom'),  # upper-left, away from station 0
        '21': ( 5, -1, 'left',  'top'),     # below-right of the compression line, away from station 2
        '3':  (-5,  2, 'right', 'bottom'),  # upper-left, clear of the combustion isobars
        '4':  ( 5,  0, 'left',  'center'),
        '45': (-5,  0, 'right', 'center'),  # left, clear of the afterburner isobar
        '5':  ( 4, -2, 'left',  'top'),    # below-right, clear of the afterburner isobar
        '6':  (-5,  0, 'right', 'center'),  # left, clear of the mixer line and isobar
        '7':  ( 5,  0, 'left',  'center'),
        '8':  ( 5,  0, 'left',  'center'),
    }

    for label, (s, T) in stations.items():
        if mode == 'Dry' and label == '7':
            continue
        dx, dy, ha, va = label_pos[label]
        ax.plot(s, T, 'o', color='k', markersize=2, zorder=3)
        ax.annotate(label, xy=(s, T), xytext=(dx, dy), textcoords='offset points',
                    ha=ha, va=va, fontsize=9)
    ax.margins(x=0.08, y=0.06)  # Leave room for the labels near the plot edges

    # 5. Fix the figure(s)
    ax.set_title(title)
    ax.set_xlabel(f'Entropy, s - $s_0$ [J/(kgK)]')
    ax.set_ylabel('Temperature, T [K]')
    ax.grid(True)
    ax.legend()

    # Save the TS diagrams
    plot_dir = Path(f'Diagrams')
    plot_dir.mkdir(exist_ok=True)
    fig.tight_layout()
    fig.savefig(plot_dir / f'Ts_Diagram_{mode}_{i}.png', dpi=300)
    
    i+=1

    print('\n')
    print(title, mode, M)
    print(f'T02: {a.T02}K')
    print(f'T021: {a.T021}K')
    print(f'T03: {a.T03}K')
    print(f'T04: {a.T04}K')
    print(f'T045: {a.T045}K')
    print(f'T05: {a.T05}K')
    print(f'T06: {a.T06}K')
    print(f'T07: {a.T07}K')
    print(f'T08: {a.T08}K')
    print(f'T8: {a.T8}K')
    print(f'T8is: {a.T8is}K')
    print('\n')


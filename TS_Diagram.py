"""
Plots the values computed in Aero_Engine.py in a T-s diagram.
"""

import matplotlib.pyplot as plt
import numpy as np
import Aero_Engine as ae

# Loop over the three different modes: Dry, Wet, and Wet at M = 2.0.
modes = ['Dry', 'Wet', 'Wet']
M_values = [0.9, 0.9, 2.0]
titles = ['Dry Mode at M = 0.9', 'Wet Mode at M = 0.9', 'Wet Mode at M = 2.0']


fig, axs = plt.subplots(3, 1, figsize=(8, 12))
for ax, (mode, M, title) in enumerate(zip(axs, modes, M_values, titles)):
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
        a.AB(PR=0.94, TIT=2200, eta_comb=0.97, LHV=43e6)
        a.nozzle(eta_is=0.96)
    elif mode == 'Dry':
        a.AB(PR=0.97)
        a.nozzle(eta_is=0.98)

    # 3. Compute the cycle efficiencies
    a.efficiencies()

    # 4. Compute the entropy values
    #TODO: WRITE A FUNCTION TO COMPUTE ENTROPY VALUES FOR EACH STATION

    # 5. Construct the compression and expansion curves
    #TODO: WRITE A FUNCTION TO CONSTRUC COMPRESSION AND EXPANSION LINES
    #TODO: HOW DOES THE ISENTROPIC EFFICIENCY OF A COMPONENT CORRESPOND TO THE SLOPE OF THE LINES?

    # 6. Construct the isobars
    #TODO: WRITE A FUNCTION TO CONSTRUCT THE ISOBARS
    #TODO: HOW ARE ISOBARS EXPRESSED IN TERMS OF S AND T?


    # 7. Assemble the T-s diagram
    #TODO: WRITE A FUNCTION TO ASSEMBLE THE T-S DIAGRAM
    ax.set_title(title)
    ax.set_xlabel('Entropy, s [J/kgK]')
    ax.set_ylabel('Temperature, T [K]')

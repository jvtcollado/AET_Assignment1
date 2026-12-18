"""
Sankey_Diagram.py: Visually plot the efficiencies of the engine on a Sankey Diagram.
"""

import matplotlib.pyplot as plt
from matplotlib.sankey import Sankey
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

#----------------------------------------------------------------------------------
#--------------------FUNCTIONS ABOVE // CODE BELOW---------------------------------
#----------------------------------------------------------------------------------

# Plotting directory
plot_dir = Path(f"Diagrams")
plot_dir.mkdir(exist_ok=True)

# Loop over the three different modes: Dry, Wet, and Wet at M = 2.0.
cases = [(0.9, 'Dry', 'Sankey_Diagram_Dry_M090'), (0.9, 'Wet', 'Sankey_Diagram_Wet_M090'), (2.0, 'Wet', 'Sankey_Diagram_Wet_M200')]

# TODO FIX THE EFFICIENCIES

for (M, mode, title) in cases:
    fig, ax = plt.subplots(figsize=(12, 7))
    ax.axis('off')
    fig.suptitle(f'F100 Sankey Diagram for {mode} mode, at M={M}', fontweight='bold', fontsize=30)

    # 0. Initialise the AeroEngine class
    a = ae.AeroEngine(M=M, p=0.22631e5, T=216, BPR=0.36, m_corr=110, mode=mode)

    # 1. Compute temperatures, pressures, and efficiencies using Aero_Engine.py
    cycleValuesModeIndependent()
    cycleValuesModeDependent(mode)
    a.efficiencies()

    # 2. Create Sankey Diagram
    sankey = Sankey(ax=ax, unit='%', scale=3/100, format='%.1f', offset=0.15)
    colors = [("#f4a582", "#d6604d"),
              ("#fdd49e", "#e3a33b"),
              ("#a6dba0", "#5aae61"),
              ("#92c5de", "#4393c3")]
    loss_mechanisms = ['Incomplete\nCombustion', 'Heat\nLosses', 'Heat\nLosses', 'Jet Stream\nKinetic\nEnergy']

    # 2a. Chemical power to heat (COMBUSTION CHAMBER)
    Pin1= 100
    Ploss1 = (1 - a.eta_comb_eff) * Pin1
    Pout1 = a.eta_comb_eff * Pin1

    sankey.add(
        flows = [Pin1, -Ploss1, -Pout1],
        labels=['Chemical\nPower', f'{loss_mechanisms[0]}', 'Heat'],
        orientations=[0, 1, 0],
        pathlengths=[0.25, 0.25, 0.4],
        trunklength=1.2,
        facecolor=colors[0][0], 
        edgecolor=colors[0][1],
        alpha = 0.85,  # NB: alpha = some transparency factor
        rotation=0
    )

    # 2b. Heat to gas power
    Pin2= Pout1
    Ploss2 = (1 - a.eta_thdy) * Pin2
    Pout2 = a.eta_thdy * Pin2

    sankey.add(
        flows = [Pin2, -Ploss2, -Pout2],
        labels=[None, f'{loss_mechanisms[1]}', 'Gas\nPower'],
        orientations=[0, 1, 0],
        pathlengths=[0.25, 0.25, 0.4],
        trunklength=2.0,  # longer trunk so the large loss visibly leaves the yellow (heat) band

        prior=0,
        connect=(2, 0),
        facecolor=colors[1][0], 
        edgecolor=colors[1][1],
        alpha = 0.85  # NB: alpha = some transparency factor
    )

    # 2c. Gas power to propulsive jet power
    Pin3= Pout2
    Ploss3 = (1 - (a.eta_jet - 0)) * Pin3
    Pout3 = (a.eta_jet - 0) * Pin3
    print(f'POUT2: {-Pout2} and PIN3: {Pin3}')
    sankey.add(
        flows = [Pin3, -Ploss3, -Pout3],
        labels=[None, f'{loss_mechanisms[2]}', 'Propulsive\nJet Power'],
        orientations=[0, 1, 0],
        pathlengths=[0.25, 0.25, 0.4],
        trunklength=1.2,
        prior=1,
        connect=(2, 0),
        facecolor=colors[2][0], 
        edgecolor=colors[2][1],
        alpha = 0.85  # NB: alpha = some transparency factor
    )

    # 2d. Propulsive jet power to thrust power
    Pin4= Pout3
    Ploss4 = (1 - a.eta_prop) * Pin4
    Pout4 = a.eta_prop * Pin4

    sankey.add(
        flows = [Pin4, -Ploss4, -Pout4],
        labels=[None, f'{loss_mechanisms[3]}', 'Thrust Power'],
        orientations=[0, 1, 0],
        pathlengths=[0.25, 0.25, 0.4],
        trunklength=1.2,
        prior=2,
        connect=(2, 0),
        facecolor=colors[3][0], 
        edgecolor=colors[3][1],
        alpha = 0.85  # NB: alpha = some transparency factor
    )

    diagrams = sankey.finish()

    # 3. Re-position and enlarge labels so they are legible and unambiguous
    label_fs = 28
    # Lowest point of the whole diagram: main-flow labels go below this
    y_bottom = min(d.patch.get_path().vertices[:, 1].min() for d in diagrams)
    y_label = y_bottom - 0.25
    # Per bottom label (Chemical Power, Heat, Gas Power, Propulsive Jet Power):
    # (extra vertical drop, horizontal alignment) so the large labels don't overlap
    bottom_layout = [(0.0, 'center'), (0.45, 'center'), (0.0, 'right'), (0.0, 'left')]
    n_bottom = 0

    for i, d in enumerate(diagrams):
        for j, text in enumerate(d.texts):
            if not text.get_text():
                continue
            text.set_fontsize(label_fs)
            tip_x, tip_y = d.tips[j]
            if j == 1:
                # Loss flow: label directly above the loss arrow tip
                text.set_position((tip_x, tip_y + 0.05))
                text.set_ha('center')
                text.set_va('bottom')
            elif j == 2 and i == len(diagrams) - 1:
                # Final useful output: label right of the arrow tip
                text.set_position((tip_x + 0.1, tip_y))
                text.set_ha('left')
                text.set_va('center')
                text.set_fontweight('bold')
            else:
                # Input / intermediate flow: label below the band at the junction,
                # with a dashed leader line pointing at the junction
                drop, ha = bottom_layout[n_bottom]
                n_bottom += 1
                y_here = y_label - drop
                ax.plot([tip_x, tip_x], [y_bottom, y_here + 0.02],
                        color='0.4', lw=0.8, ls='--')
                dx = {'center': 0.0, 'right': 0.05, 'left': -0.05}[ha]
                text.set_position((tip_x + dx, y_here))
                text.set_ha(ha)
                text.set_va('top')

    ax.autoscale_view()
    ax.margins(x=0.02, y=0.15)
    x0, x1 = ax.get_xlim()
    ax.set_xlim(x0, x1 + 1.1)  # room for the 'Thrust Power' label on the right
    fig.tight_layout()
    fig.savefig(plot_dir / f'{title}.png')



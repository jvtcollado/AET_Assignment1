'''
AeroEngine class, contains all engine components and computes the flow through each.
TODO: Double check correctness and consistency of code -> Double check equations and make t-s diagram
'''

import numpy as np

class AeroEngine:
    def __init__(self, M, p, T, BPR, m_corr, mode):
        # Air and gas properties
        self.cp_a = 1000
        self.k_a = 1.4
        self.cp_g = 1150
        self.k_g = 1.33
        self.R_a = self.cp_a*(self.k_a-1)/self.k_a
        self.R_g = self.cp_g*(self.k_g-1)/self.k_g
        
        # Free stream Mach number and velocity
        self.M0 = M
        self.v0 = M*np.sqrt(self.k_a*self.R_a*T)

        # Static quantities
        self.p0 = p
        self.T0 = T

        # Total quantities
        self.p00 = self.p0*(1+(self.k_a-1)/2*self.M0**2)**(self.k_a/(self.k_a-1))
        self.T00 = self.T0*(1+(self.k_a-1)/2*self.M0**2)

        # Actual mass flow rate
        self.m = m_corr*self.p00/101325*np.sqrt(288.15/self.T00)

        # Bypass ratio
        self.BPR = BPR

        # Mode: Dry or Wet
        self.mode = mode

    # Compute inlet
    def inlet(self):
        # Define inlet pressure ratio based on Mach number
        if self.M0 >= 1:
            IPR = 1-0.075*(self.M0-1)**1.35
        else: IPR = 0.98
            
        # Total pressure drop
        self.p02 = self.p00*IPR
        # Total temperature remains constant
        self.T02 = self.T00

    # Compute fan 
    def fan(self, PR, eta_is):
        # Total pressure increase
        self.p021 = self.p02*PR
        # Total temperature increase
        self.T021 = self.T02*(1+1/eta_is*((self.p021/self.p02)**((self.k_a-1)/self.k_a)-1))
        # Mass flow rates
        self.mb = self.BPR*self.m/(1+self.BPR)
        self.mc = self.m-self.mb
        # Work done on fan
        self.Wfan = self.m*self.cp_a*(self.T021-self.T02)

    # Compute HPC
    def HPC(self, PR, eta_is):
        # Total pressure increase
        self.p03 = self.p021*PR
        # Total temperature increase
        self.T03 = self.T021*(1+1/eta_is*((self.p03/self.p021)**((self.k_a-1)/self.k_a)-1))
        # Work done on HPC
        self.WHPC = self.mc*self.cp_a*(self.T03-self.T021)

    # Compute combustion chamber
    def CC(self, TIT, PR, eta_comb, LHV):
        # Set TIT
        self.T04 = TIT
        # Required fuel flow
        self.mf = self.mc*self.cp_g*(self.T04-self.T03)/(eta_comb*LHV)
        self.m4 = self.mc+self.mf
        # Total Pressure drop 
        self.p04 = PR*self.p03
        self.eta_comb_CC = eta_comb
        self.LHV = LHV

    # Compute HPT
    def HPT(self, eta_is, eta_m):
        # Work required by turbine
        self.WHPT = self.WHPC/eta_m
        # Resulting total temperature drop
        self.T045 = self.T04-self.WHPT/(self.m4*self.cp_g)
        # Resulting total pressure drop
        self.p045 = self.p04*(1-(1-self.T045/self.T04)/eta_is)**(self.k_g/(self.k_g-1))

    # Compute LPT
    def LPT(self, eta_is, eta_m):
        # Work required by turbine
        self.WLPT = self.Wfan/eta_m
        # Resulting total temperature drop
        self.T05 = self.T045-self.WLPT/(self.m4*self.cp_g)
        # Resulting total pressure drop
        self.p05 = self.p045*(1-(1-self.T05/self.T045)/eta_is)**(self.k_g/(self.k_g-1))

        # Compute gas generator temperature and pressure
        self.T0g = self.T04 - self.mc*self.cp_a*(self.T03-self.T02)/(self.cp_g*(self.m4)*eta_m)
        self.p0g = self.p04*(1-(1-self.T0g/self.T04)/eta_is)**(self.k_g/(self.k_g-1))
        # Compute gas generator specific power
        self.Wgg = (1+self.mf/self.mc)*self.cp_g*self.T0g*(1-(self.p02/self.p0g)**((self.k_g-1)/self.k_g))

    # Compute mixer
    def mixer(self):
        # Total mass flow
        self.m6 = self.m4+self.mb
        # Mass flow averaged total pressure
        self.p06 = (self.m4*self.p05+self.mb*self.p021)/self.m6
        # Total pressure from conservation of total enthalpy (H6 = H21 + H5)
        self.T06 = (self.cp_a*self.T021*self.mb+self.cp_g*self.T05*self.m4)/(self.cp_g*self.m6)

    # Compute afterburner
    def AB(self, PR, T_AB=None, eta_comb=None, LHV=None):
        if self.mode == 'Wet':
            # Set afterburner temperature
            self.T07 = T_AB
            # Required fuel flow
            self.mfab = self.m6*self.cp_g*(self.T07-self.T06)/(eta_comb*LHV)
            self.m7 = self.m6 + self.mfab
        elif self.mode == 'Dry':
            # Total temperature remains constant
            self.T07 = self.T06
            # Mass flow remains constant
            self.m7 = self.m6
        else: raise ValueError('Invalid afterburner operating mode. Use "Dry" or "Wet".')
        # Total pressure drop 
        self.p07 = PR*self.p06
        self.eta_comb_AB = (eta_comb if eta_comb is not None else 1.0)

    # Compute nozzle
    def nozzle(self, eta_is):
        p_crit = self.p07*(1-1/eta_is*(self.k_g-1)/(self.k_g+1))**(self.k_g/(self.k_g-1))
        if self.p0 <= p_crit:
            self.nozzle_choke = True
            self.T8 = 2*self.T07/(self.k_g+1)
            self.p8 = p_crit
            self.v8 = np.sqrt(self.k_g*self.R_g*self.T8)
            self.rho8 = self.p8/(self.R_g*self.T8)
            self.A8 = self.m7/(self.rho8*self.v8)
            # Effective jet velocity
            self.v8eff = self.v8+(self.p8-self.p0)*self.A8/self.m7
            self.T8is = self.T07*(self.p8/self.p07)**((self.k_g-1)/self.k_g)
        else:
            self.nozzle_choke = False
            self.p8 = self.p0
            self.T8is = self.T07*(self.p8/self.p07)**((self.k_g-1)/self.k_g)
            self.v8 = np.sqrt(2*self.cp_g*eta_is*(self.T07 - self.T8is))
            self.v8eff = self.v8
            self.T8 = self.T07 - eta_is*(self.T07 - self.T8is)
        self.thrust = self.m7*self.v8eff - self.m*self.v0
        # Compute total quantities at station 8
        self.T08 = self.T8 + self.v8**2/(2*self.cp_g)
        self.p08 = self.p8*(self.T08/self.T8)**(self.k_g/(self.k_g-1))

    # Function to calculate efficiencies
    def efficiencies(self):
        if self.mode == "Dry":
            self.mfab = 0
        self.Wgg = self.cp_g*self.T07*(1-(self.p02/self.p07)**((self.k_g-1)/self.k_g))
        self.eta_thdy = self.Wgg/(self.mf/self.mc*self.LHV*self.eta_comb_CC+self.mfab/self.m6*self.LHV*self.eta_comb_AB)
        self.eta_jet = 0.5*self.m7*(self.v8eff**2-self.v0**2)/(self.Wgg*self.m7)
        self.eta_th = 0.5*self.m7*(self.v8eff**2-self.v0**2)/((self.mf+self.mfab)*self.LHV)
        self.eta_prop = (self.v8eff-self.v0)*self.v0/(0.5*(self.v8eff**2-self.v0**2))
        self.eta_tot = self.m7*(self.v8eff-self.v0)*self.v0/((self.mf+self.mfab)*self.LHV)
        self.eta_comb_eff = self.eta_th/(self.eta_thdy*self.eta_jet)
        # Sanity check: multiplying efficiencies should be consistent with eta_th and eta_tot    
        # if self.mode == 'Dry':
        #     assert np.isclose(self.eta_comb_eff, self.eta_comb_CC, rtol=1e-2), "Combustion, thermodynamic, and jet efficiencies do not multiply to thermal efficiency"
        assert np.isclose(self.eta_th*self.eta_prop, self.eta_tot, rtol=1e-2), "Thermal and propulsive efficiencies do not multiply to total efficiency"  


# Test
if __name__ == '__main__':
    a = AeroEngine(0.9, 0.22631e5, 216, 0.36, 110, 'Dry')
    a.inlet()
    a.fan(3,0.85)
    a.HPC(32/3,0.85)
    a.CC(1700,0.95,0.99,43e6)
    a.HPT(0.87,0.99)
    a.LPT(0.87,0.99)
    a.mixer()
    a.AB(0.97)
    a.nozzle(0.98)
    a.efficiencies()
    print(f"Dry T04 = {a.T04:.2f}K")
    print(f"Dry T045 = {a.T045:.2f}K")
    print(f"Dry T0g = {a.T0g:.2f}K")
    print(f"Dry T05 = {a.T05:.2f}K")
    print(f"Dry T06 = {a.T06:.2f}K")
    print(f"Dry T07 = {a.T07    :.2f}K")
    print(f"Dry T08 = {a.T08:.2f}K")
    print(f"Dry T8 = {a.T8:.2f}K")
    print(f"Dry T8is = {a.T8is:.2f}K")
    print(f"Dry exit velocity = {a.v8:.2f}m/s")
    print(f"Dry Thrust = {a.thrust:.2f}N")
    print(f"\nDry thermodynamic efficiency = {a.eta_thdy:.3f}")
    print(f"Dry effective combustion efficiency = {a.eta_comb_eff:.3f}")
    print(f"Dry jet efficiency = {a.eta_jet:.3f}")
    print(f"Dry thermal efficiency = {a.eta_th:.3f}")
    print(f"Dry propulsive efficiency = {a.eta_prop:.3f}")
    print(f"Dry total efficiency = {a.eta_tot:.3f}\n\n")

    b = AeroEngine(0.9, 0.22631e5, 216, 0.36, 110, 'Wet')
    b.inlet()
    b.fan(3,0.85)
    b.HPC(32/3,0.85)
    b.CC(1700,0.95,0.99,43e6)
    b.HPT(0.87,0.99)
    b.LPT(0.87,0.99)
    b.mixer()
    b.AB(0.94,2200,0.97,43e6)
    b.nozzle(0.96)
    b.efficiencies()
    print(f"Wet T04 = {b.T04:.2f}K")
    print(f"Wet T045 = {b.T045:.2f}K")
    print(f"Wet T0g = {b.T0g:.2f}K")
    print(f"Wet T05 = {b.T05:.2f}K")
    print(f"Wet T06 = {b.T06:.2f}K")
    print(f"Wet T07 = {b.T07:.2f}K")
    print(f"Wet T08 = {b.T08:.2f}K")
    print(f"Wet T8 = {b.T8:.2f}K")
    print(f"Wet T8is = {b.T8is:.2f}K")
    print(f"Wet exit velocity = {b.v8:.2f}m/s")
    print(f"Wet Thrust = {b.thrust:.2f}N")
    print(f"\nWet thermodynamic efficiency = {b.eta_thdy:.3f}")
    print(f"Wet effective combustion efficiency = {b.eta_comb_eff:.3f}")
    print(f"Wet jet efficiency = {b.eta_jet:.3f}")
    print(f"Wet thermal efficiency = {b.eta_th:.3f}")
    print(f"Wet propulsive efficiency = {b.eta_prop:.3f}")
    print(f"Wet total efficiency = {b.eta_tot:.3f}")
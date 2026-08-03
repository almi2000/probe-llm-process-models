import numpy as np

def rhs(t, y, params):
    # Constants and parameters
    F0 = params['F0']  # volumetric flow rate of feed (m^3/s)
    R = params['R']   # volumetric flow rate of recycle stream (m^3/s)
    V1 = params['V1']  # constant volume of reactor 1 (m^3)
    V2 = params['V2']  # constant volume of reactor 2 (m^3)
    k = params['k']   # reaction rate constant (s^-1)

    CA0 = params['CA0']  # inlet concentration of species A (mol/m^3)
    CB0 = params['CB0']  # inlet concentration of species B (mol/m^3)

    # Calculate the flow rates
    F = F0 + R  # total volumetric flow rate

    # Reactor 1
    dCA1dt = -k * CA1 / V1  # mass balance for species A in reactor 1
    dCB1dt = k * CA1 / V1  # mass balance for species B in reactor 1
    dCA2dt = (F0 * CB0 + R * CB1) / F - k * CA1 / V1  # mass balance for species A in reactor 2
    dCB2dt = (F0 * CA0 + R * CA1) / F - k * CB1 / V1  # mass balance for species B in reactor 2

    # State vector y: [CA1, CB1, CA2, CB2]
    return np.array([dCA1dt, dCB1dt, dCA2dt, dCB2dt])
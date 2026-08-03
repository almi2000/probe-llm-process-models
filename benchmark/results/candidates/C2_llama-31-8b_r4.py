import numpy as np

def rhs(t, y, params):
    # Assuming constant density and isothermal conditions
    F0 = params['F0']  # m^3/s
    R = params['R']  # m^3/s
    V1 = params['V1']  # m^3
    V2 = params['V2']  # m^3
    k = params['k']  # s^-1
    CA0 = params['CA0']  # mol/m^3
    CB0 = params['CB0']  # mol/m^3

    CA1, CB1, CA2, CB2 = y
    
    dCA1dt = (F0 * CA0 + R * CA2 - F0 * CA1 - k * V1 * CA1) / V1
    dCB1dt = (F0 * CB0 + R * CB2 + k * V1 * CA1) / V1
    
    # Assuming no accumulation in reactor 2 due to perfect mixing
    dCA2dt = (R * CA1 - F0 * CA2 - k * V2 * CA2) / V2
    dCB2dt = (R * CB1 + k * V2 * CA2) / V2
    
    return [dCA1dt, dCB1dt, dCA2dt, dCB2dt]
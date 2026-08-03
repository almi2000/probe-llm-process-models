import numpy as np

def rhs(t, y, params):
    # assume constant liquid density and isothermal conditions
    F0 = params['F0']  # mol/s
    R = params['R']  # mol/s
    V1 = params['V1']  # m^3
    V2 = params['V2']  # m^3
    k = params['k']  # s^-1
    CA0 = params['CA0']  # mol/m^3
    CB0 = params['CB0']  # mol/m^3
    
    CA1, CB1, CA2, CB2 = y  # unpack state vector
    
    d_CA1_dt = (F0 * CA0 + R * CA2 - F0 * CA1 - k * V1 * CA1) / V1
    d_CB1_dt = (F0 * CB0 + R * CB2 - F0 * CB1 + k * V1 * CA1) / V1
    
    d_CA2_dt = (-R * CA2 + F0 * CA1) / V2
    d_CB2_dt = (-R * CB2 + F0 * CB1) / V2
    
    return [d_CA1_dt, d_CB1_dt, d_CA2_dt, d_CB2_dt]
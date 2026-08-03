import numpy as np

def rhs(t, y, params):
    # Constants and conversion factors
    F = params['F']
    V = params['V']
    k0 = params['k0']
    Ea = params['Ea']
    R = params['R']
    dHr = -params['dHr']  # Note: dHr is negative for exothermic reaction
    rho = params['rho']
    Cp = params['Cp']
    UA = params['UA']
    
    CAin = params['CAin']
    CBin = params['CBin']
    Tin = params['Tin']
    Tc = params['Tc']

    # State vector y: [C_A, C_B, T]
    CA, CB, T = y

    # Volume flow rate F
    dV_dt = 0  # Constant liquid volume V
    
    # Concentration changes due to reaction and feed
    dCA_dt = -k0 * CA * np.exp(-Ea/(R*T)) + (F/V) * (CAin - CA)
    
    # Concentration change of B due to reaction
    dB_dt = k0 * CA * np.exp(-Ea/(R*T))
    
    # Heat transfer through the jacket
    dT_dt = (-UA * (T - Tc)) / (rho * Cp)

    return [dCA_dt, dB_dt, dT_dt]
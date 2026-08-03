import numpy as np

def rhs(t, y, params):
    # Assuming constant liquid density and no outflow
    Fin = params['Fin']  # m^3/s
    k = params['k']  # s^-1
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3
    
    C_A, C_B, V = y  # state vector in order: [C_A, C_B, V]
    
    dC_A_dt = -k * C_A * V  # rate of change of A concentration
    dC_B_dt = k * C_A * V  # rate of change of B concentration
    
    # Mass balance for the volume (no outflow)
    dV_dt = Fin  # rate of change of liquid volume
    
    return [dC_A_dt, dC_B_dt, dV_dt]
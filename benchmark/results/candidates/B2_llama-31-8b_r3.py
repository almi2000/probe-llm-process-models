import numpy as np

def rhs(t, y, params):
    # Assuming constant liquid density and no outflow
    Fin = params['Fin']  # m^3/s
    k = params['k']  # s^-1
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3
    
    C_A, C_B, V = y  # mol/m^3, mol/m^3, m^3
    
    dC_A_dt = -k * C_A * V + CAin * Fin / V
    dC_B_dt = k * C_A * V
    dV_dt = Fin
    
    return [dC_A_dt, dC_B_dt, dV_dt]
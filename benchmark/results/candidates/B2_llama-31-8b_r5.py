import numpy as np

def rhs(t, y, params):
    # Assuming constant density and thus volume is directly proportional to mass (or moles)
    Fin = params['Fin']  # m^3/s
    k = params['k']       # s^-1
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3
    
    # Time derivatives of concentrations and volume (mol/m^3/s, m^3/s)
    dC_A_dt = -k * y[0] * y[2]
    dC_B_dt = k * y[0] * y[2] - Fin / y[2] * CAin
    dV_dt = Fin  # Since there's no outflow
    
    return [dC_A_dt, dC_B_dt, dV_dt]
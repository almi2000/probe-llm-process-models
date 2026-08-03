import numpy as np

def rhs(t, y, params):
    # Assume constant liquid density and isothermal conditions
    C_A = y[0]
    C_B = y[1]

    F = params['F']  # (m^3/s)
    V = params['V']  # (m^3)
    k = params['k']  # (1/m^3/s)
    CAin = params['CAin']  # (mol/m^3)
    CBin = params['CBin']  # (mol/m^3)

    dC_A_dt = (-2*k*C_A**2) / V - (C_A - CAin) / V * F
    dC_B_dt = k*C_A**2 / V + (C_A - CAin) / V * F

    return [dC_A_dt, dC_B_dt]
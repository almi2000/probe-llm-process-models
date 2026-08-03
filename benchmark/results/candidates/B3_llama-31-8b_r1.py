import numpy as np

def rhs(t, y, params):
    # assume constant liquid density and isothermal conditions
    F = params['F']  # (m^3/s)
    V = params['V']  # (m^3)
    k = params['k']  # (1/m^3/s)
    CAin = params['CAin']  # (mol/m^3)
    CBin = params['CBin']  # (mol/m^3)

    dC_A_dt = (-2*k*y[0]**2) / V + (CAin/F) - y[0]/V
    dC_B_dt = k*y[0]**2/V + (CBin/F) - y[1]/V

    return np.array([dC_A_dt, dC_B_dt])
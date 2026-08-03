import numpy as np

def rhs(t, y, params):
    # Assume constant liquid density and isothermal conditions
    F = params['F']  # mol/s
    V = params['V']  # m^3
    k = params['k']  # s^-1
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3
    
    dC_A_dt = (F / V) * (CAin - y[0]) - k * y[0]
    dC_B_dt = (F / V) * CBin + k * y[0]  # Note: C_B is a product, so its rate of change is the reaction rate
    
    return [dC_A_dt, dC_B_dt]
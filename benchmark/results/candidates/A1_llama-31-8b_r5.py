import numpy as np

def rhs(t, y, params):
    # Assuming constant liquid density and isothermal conditions
    # Calculating concentrations of A and B in mol/m^3
    C_A = y[0]
    C_B = y[1]

    # Extracting parameters from the dictionary
    F = params['F']  # m^3/s
    V = params['V']  # m^3
    k = params['k']  # s^-1
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3

    # Time derivatives of the reactor concentrations (mol/m^3/s)
    dC_A_dt = -k * C_A + (F/V) * CAin
    dC_B_dt = k * C_A - (F/V) * CBin

    return [dC_A_dt, dC_B_dt]
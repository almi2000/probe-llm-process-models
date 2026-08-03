import numpy as np

def rhs(t, y, params):
    # Assume constant liquid density and no heat transfer
    F = params['F']  # m^3/s
    V = params['V']  # m^3
    k = params['k']  # 1/s
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3

    # Calculate the volumetric flow rate of species A and B
    dC_Adt = -2 * k * y[0] * y[0]
    dC_Bdt = 2 * k * y[0]

    return np.array([dC_Adt, dC_Bdt])
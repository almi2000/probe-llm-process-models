import numpy as np

def rhs(t, y, params):
    # Assuming constant liquid density and isothermal conditions
    CA = y[0]
    CB = y[1]

    F = params['F']  # m^3/s
    V = params['V']  # m^3
    k = params['k']  # s^-1
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3

    dCAdt = (F / V) * (CAin - CA) - k * CA
    dCBdt = (F / V) * (CBin - CB) + k * CA
    
    return [dCAdt, dCBdt]
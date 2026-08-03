import numpy as np

def rhs(t, y, params):
    # Assuming constant liquid density and isothermal conditions
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    dCAdt = (F/V) * (CAin - y[0]) - k * y[0]
    dCBDt = (F/V) * (CBin - y[1]) + k * y[0]

    return [dCAdt, dCBDt]
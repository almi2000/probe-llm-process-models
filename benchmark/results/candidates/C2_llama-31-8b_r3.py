import numpy as np

def rhs(t, y, params):
    # Assuming constant liquid density and isothermal conditions
    F0 = params['F0']  # mol/s
    R = params['R']  # mol/s
    V1 = params['V1']  # m^3
    V2 = params['V2']  # m^3
    k = params['k']  # s^-1
    CA0 = params['CA0']  # mol/m^3
    CB0 = params['CB0']  # mol/m^3

    # Calculate the flow rates through each reactor and the recycle stream
    F1 = (F0 + R) / (1 + k * V1 / (R + F0))
    F2 = F1
    FR = R / (R + F0)

    # Compute the reaction rate in each reactor
    r1 = -k * y[0]
    r2 = -k * y[2]

    # Update the state vector
    dCA1dt = (F0 * CA0 + FR * y[2] - F1 * y[0]) / V1 + r1
    dCB1dt = (F0 * CB0 + FR * y[3] - F1 * y[1]) / V1 - r1
    dCA2dt = (F1 * y[0] - F2 * y[2]) / V2 + r2
    dCB2dt = (F1 * y[1] - F2 * y[3]) / V2 - r2

    return [dCA1dt, dCB1dt, dCA2dt, dCB2dt]
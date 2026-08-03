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

    # Calculate flow rates through each reactor and recycle stream
    F1 = F0 + R
    F2 = F1 - R

    # Calculate reaction rates in each reactor (A -> B)
    r_A1 = k * y[0]
    r_B1 = -k * y[0]  # Conservation of mass for species B
    r_A2 = k * y[2]
    r_B2 = -k * y[2]

    # Calculate outlet concentrations from each reactor
    CA_out_1 = (F0 * CA0 + R * y[2]) / F1
    CB_out_1 = (F0 * CB0 + R * y[3] + V1 * r_B1) / F1
    CA_out_2 = (R * y[2] + F2 * y[2] - R * y[0]) / F1
    CB_out_2 = (R * y[3] + F2 * y[3] + V2 * r_B2) / F1

    # Calculate time derivatives of state variables
    dydt = [F1/V1 * CA_out_1 - y[0],  # dCA1/dt
            F1/V1 * CB_out_1 - y[1],
            F1/V2 * CA_out_2 - y[2],
            F1/V2 * CB_out_2 - y[3]]

    return dydt
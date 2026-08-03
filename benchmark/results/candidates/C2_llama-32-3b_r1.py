import numpy as np

def rhs(t, y, params):
    # Constants and parameters
    F0 = params['F0']
    R = params['R']
    V1 = params['V1']
    V2 = params['V2']
    k = params['k']
    CA0 = params['CA0']
    CB0 = params['CB0']

    # Assumption: no mass transfer between phases
    # No density changes, constant liquid volume
    dCA1_dt = -F0 * y[0] / V1  # rate of change in CA1 due to inlet flow and reaction
    dCB1_dt = F0 * k * y[0] / V1  # rate of change in CB1 due to reaction
    
    dCA2_dt = R * (y[0] - CA2) / V2 + F0 * y[0] / V2  # rate of change in CA2 due to recycle and inlet flow
    dCB2_dt = R * k * y[1] / V2 + F0 * k * y[0] / V2  # rate of change in CB2 due to reaction
    
    return np.array([dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt])  # CA1, CB1, CA2, CB2
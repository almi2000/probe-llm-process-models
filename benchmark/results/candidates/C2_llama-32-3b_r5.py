import numpy as np

def rhs(t, y, params):
    # Assume constant inlet concentrations CA0 and CB0
    CA0, CB0 = params['CA0'], params['CB0']
    
    F0, R, V1, V2, k = params['F0'], params['R'], params['V1'], params['V2'], params['k']

    # Calculate outlet concentrations of reactor 1
    CA1_out, CB1_out = y[:2]
    CA1, CB1 = CA1_out - F0 * CA0 + R * (CA1_out - CA0) / V1, CB1_out - F0 * CB0 + R * (CB1_out - CB0) / V1

    # Calculate outlet concentrations of reactor 2
    CA2_out, CB2_out = y[2:]
    CA2, CB2 = CA2_out - R * (CA2_out - CA1) / V2, CB2_out - R * (CB2_out - CB1) / V2

    # Calculate rates of reaction in reactor 1 and 2
    dCA1_dt, dCB1_dt = F0 * k * (CA0 - CA1), F0 * k * (CB0 - CB1)
    dCA2_dt, dCB2_dt = R * k * (CA1 - CA2), R * k * (CB1 - CB2)

    # Return the time derivative of state vector y
    return np.array([dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt])
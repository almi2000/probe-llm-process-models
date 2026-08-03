import numpy as np

def rhs(t, y, params):
    # Assuming constant liquid volume V and perfect mixing
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # liquid volume (m^3)
    
    # Inlet concentrations in mol/m^3
    CAin = params['CAin']
    CBin = params['CBin']

    # Rate constant for the irreversible first-order reaction A -> B
    k = params['k']

    # Calculate the outlet flow rates and concentrations using the conservation of mass equations
    dC_A_dt = -k * y[0] + F * CAin / V  # reaction rate minus inlet concentration times volumetric flow rate
    dC_B_dt = k * y[0] - F * CBin / V  # reaction rate plus inlet concentration times volumetric flow rate

    return np.array([dC_A_dt, dC_B_dt])  # state vector: [C_A, C_B]
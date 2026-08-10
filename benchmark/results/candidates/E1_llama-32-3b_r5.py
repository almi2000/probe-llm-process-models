import numpy as np

def rhs(t, y, params):
    # Constants and input parameters
    F = params['F']
    V = params['V']
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    k4 = params['k4']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    CEin = params['CEin']

    # Input concentrations
    C_A_in = CAin * F / V
    C_B_in = CBin * F / V
    C_C_in = CCin * F / V
    C_D_in = CDin * F / V
    C_E_in = CEin * F / V

    # Net generation rates
    r1 = k1 * y[1]**2  # Reaction R1: 2 B -> C + 2 E
    r2 = k2 * y[0]     # Reaction R2: A   -> E
    r3 = k3 * y[1]     # Reaction R3: B   -> C + D
    r4 = k4 * y[1]     # Reaction R4: B   -> A + D

    # Species mole balances (accumulation = inflow - outflow + net generation)
    dC_A_dt = F * C_A_in - F * y[0]
    dC_B_dt = F * C_B_in - F * y[1] - r1 - r4
    dC_C_dt = F * C_C_in + r1 - F * y[2]
    dC_D_dt = F * C_D_in + r3 - F * y[3]
    dC_E_dt = F * C_E_in + 2*r1 + r2 - F * y[4]

    return np.array([dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt, dC_E_dt])
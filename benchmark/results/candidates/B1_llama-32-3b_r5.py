import numpy as np

def rhs(t, y, params):
    # Constants and parameters
    F = params['F']
    V = params['V']
    k0 = params['k0']
    Ea = params['Ea']
    R = params['R']
    dHr = params['dHr']
    rho = params['rho']
    Cp = params['Cp']
    UA = params['UA']
    Tin = params['Tin']
    Tc = params['Tc']
    CAin = params['CAin']
    CBin = params['CBin']

    # State vector
    C_A, C_B, T = y

    # Assuming steady-state operation (dC_A/dt = dC_B/dt)
    dC_A_dt = -k0 * k(T) * C_A  # First-order reaction with Arrhenius rate constant
    dC_B_dt = k0 * k(T) * C_A  # Product of the first-order reaction

    # Heat transfer through the jacket
    dT_dt = (UA / (rho * Cp)) * (Tc - T)  # Cooling curve for a jacket

    return np.array([dC_A_dt, dC_B_dt, dT_dt])  # Return the derivatives of state variables
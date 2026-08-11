import numpy as np

def rhs(t, y, params):
    """
    CSTR with first-order reaction A -> B and jacket cooling.
    State: y = [C_A, C_B, T] (mol/m^3, mol/m^3, K)
    """
    C_A, C_B, T = y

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

    k = k0 * np.exp(-Ea / (R * T))
    r_A = k * C_A

    dC_A_dt = F/V * (CAin - C_A) - r_A
    dC_B_dt = F/V * (CBin - C_B) + r_A
    dT_dt = F/V * (Tin - T) + (-dHr) / (rho * Cp) * r_A - UA / (rho * Cp * V) * (T - Tc)

    return np.array([dC_A_dt, dC_B_dt, dT_dt])

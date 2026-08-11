import numpy as np

def rhs(t, y, params):
    """
    CSTR with first-order reaction A -> B.
    State: y = [C_A, C_B, T] in mol/m^3, mol/m^3, K
    Assumptions: constant rho, Cp; perfect mixing; dHr in J/mol (neg exothermic).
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
    r = k * C_A

    dC_A_dt = (F / V) * (CAin - C_A) - r
    dC_B_dt = (F / V) * (CBin - C_B) + r
    dT_dt = (F / V) * (Tin - T) - (UA / (rho * V * Cp)) * (T - Tc) - (dHr / (rho * Cp)) * r

    return np.array([dC_A_dt, dC_B_dt, dT_dt])

def rhs(t, y, params):
    import numpy as np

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

    dCA_dt = (F / V) * (CAin - C_A) - r
    dCB_dt = (F / V) * (CBin - C_B) + r
    dT_dt = (F / V) * (Tin - T) - (UA / (V * rho * Cp)) * (T - Tc) + (-dHr / (rho * Cp)) * r

    return np.array([dCA_dt, dCB_dt, dT_dt])

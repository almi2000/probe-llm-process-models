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
    r_A = k * C_A
    tau_inv = F / V

    dC_A_dt = tau_inv * (CAin - C_A) - r_A
    dC_B_dt = tau_inv * (CBin - C_B) + r_A
    dT_dt = tau_inv * (Tin - T) \
            + (-dHr / (rho * Cp)) * r_A \
            - (UA / (rho * V * Cp)) * (T - Tc)

    return np.array([dC_A_dt, dC_B_dt, dT_dt])

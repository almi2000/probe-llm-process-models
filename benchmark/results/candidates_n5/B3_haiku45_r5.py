def rhs(t, y, params):
    # Assumptions: perfect mixing, constant V and density, r = k*C_A^2,
    # stoichiometry 2A -> B: A consumption = 2r, B formation = r.
    C_A, C_B = y
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    dC_A_dt = (F / V) * (CAin - C_A) - 2 * k * C_A**2
    dC_B_dt = (F / V) * (CBin - C_B) + k * C_A**2

    return [dC_A_dt, dC_B_dt]

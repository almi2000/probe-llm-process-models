def rhs(t, y, params):
    """
    RHS for CSTR with 2A -> B reaction, second-order in A.
    r = k*C_A^2; stoichiometry 2 mol A per 1 mol B.
    """
    C_A, C_B = y
    F = params['F']
    V = params['V']
    k = params['k']
    C_Ain = params['CAin']
    C_Bin = params['CBin']

    r = k * C_A**2

    dC_A_dt = (F / V) * (C_Ain - C_A) - 2 * r
    dC_B_dt = (F / V) * (C_Bin - C_B) + r

    return [dC_A_dt, dC_B_dt]

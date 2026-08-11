def rhs(t, y, params):
    """
    CSTR mole balances for isothermal reaction network.
    Assumptions: constant density, perfectly mixed, mass-action kinetics.
    """
    C_A, C_B, C_C, C_D, C_E = y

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

    r1 = k1 * C_B**2
    r2 = k2 * C_A
    r3 = k3 * C_B
    r4 = k4 * C_B

    r_A = -r2 + r4
    r_B = -2*r1 - r3 - r4
    r_C = r1 + r3
    r_D = r3 + r4
    r_E = 2*r1 + r2

    dydt = [
        (F/V) * (CAin - C_A) + r_A,
        (F/V) * (CBin - C_B) + r_B,
        (F/V) * (CCin - C_C) + r_C,
        (F/V) * (CDin - C_D) + r_D,
        (F/V) * (CEin - C_E) + r_E
    ]

    return dydt

def rhs(t, y, params):
    """
    CSTR mole balance for species A, B, C, D, E with 4 reactions.
    Assumptions: constant V and density, perfect mixing, irreversible reactions.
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

    tau = V / F

    dCadt = (CAin - C_A) / tau - r2 + r4
    dCbdt = (CBin - C_B) / tau - 2*r1 - r3 - r4
    dCcdt = (CCin - C_C) / tau + r1 + r3
    dCddt = (CDin - C_D) / tau + r3 + r4
    dCedt = (CEin - C_E) / tau + 2*r1 + r2

    return [dCadt, dCbdt, dCcdt, dCddt, dCedt]

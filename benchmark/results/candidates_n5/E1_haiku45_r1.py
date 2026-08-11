def rhs(t, y, params):
    """
    CSTR isothermal mole balances for species A, B, C, D, E.
    Assumptions: constant volume/density, perfect mixing, isothermal, mass-action kinetics.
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

    dCadt = (F/V) * (CAin - C_A) + (-r2 + r4)
    dCbdt = (F/V) * (CBin - C_B) + (-2*r1 - r3 - r4)
    dCcdt = (F/V) * (CCin - C_C) + (r1 + r3)
    dCddt = (F/V) * (CDin - C_D) + (r3 + r4)
    dCedt = (F/V) * (CEin - C_E) + (2*r1 + r2)

    return [dCadt, dCbdt, dCcdt, dCddt, dCedt]

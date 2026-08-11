def rhs(t, y, params):
    """
    ODE right-hand side for isothermal CSTR with 5 species and 4 reactions.
    Assumptions: constant volume/density, perfectly mixed, mass-action, irreversible.
    """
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

    C_A, C_B, C_C, C_D, C_E = y

    r1 = k1 * C_B**2
    r2 = k2 * C_A
    r3 = k3 * C_B
    r4 = k4 * C_B

    dCA_dt = (F/V) * (CAin - C_A) - r2 + r4
    dCB_dt = (F/V) * (CBin - C_B) - 2*r1 - r3 - r4
    dCC_dt = (F/V) * (CCin - C_C) + r1 + r3
    dCD_dt = (F/V) * (CDin - C_D) + r3 + r4
    dCE_dt = (F/V) * (CEin - C_E) + 2*r1 + r2

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]

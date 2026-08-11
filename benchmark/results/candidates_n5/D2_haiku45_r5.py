def rhs(t, y, params):
    """
    CSTR mass balance with Van de Vusse reactions.
    Assumptions: isothermal, perfectly mixed, constant volume and density.
    """
    C_A, C_B, C_C, C_D = y

    F = params['F']
    V = params['V']
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']

    tau = V / F

    r1 = k1 * C_A
    r2 = k2 * C_B
    r3 = k3 * C_A**2

    dC_A_dt = (1 / tau) * (CAin - C_A) - r1 - 2 * r3
    dC_B_dt = (1 / tau) * (CBin - C_B) + r1 - r2
    dC_C_dt = (1 / tau) * (CCin - C_C) + r2
    dC_D_dt = (1 / tau) * (CDin - C_D) + r3

    return [dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt]

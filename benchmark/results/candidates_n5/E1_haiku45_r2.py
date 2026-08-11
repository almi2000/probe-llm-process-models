def rhs(t, y, params):
    """
    CSTR mole balance ODEs for 5-species system with 4 irreversible reactions.
    Assumptions: isothermal, perfectly mixed, constant V and density, mass-action kinetics.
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

    tau = V / F

    r1 = k1 * C_B**2
    r2 = k2 * C_A
    r3 = k3 * C_B
    r4 = k4 * C_B

    dCA_dt = (1/tau) * (CAin - C_A) + (-r2 + r4)
    dCB_dt = (1/tau) * (CBin - C_B) + (-2*r1 - r3 - r4)
    dCC_dt = (1/tau) * (CCin - C_C) + (r1 + r3)
    dCD_dt = (1/tau) * (CDin - C_D) + (r3 + r4)
    dCE_dt = (1/tau) * (CEin - C_E) + (2*r1 + r2)

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]

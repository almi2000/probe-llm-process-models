def rhs(t, y, params):
    """
    Van de Vusse CSTR. A->B (r1=k1*CA), B->C (r2=k2*CB), 2A->D (r3=k3*CA^2).
    Assumptions: isothermal, constant volume/density, perfect mixing.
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

    dCA_dt = (1/tau) * (CAin - C_A) - r1 - 2*r3
    dCB_dt = (1/tau) * (CBin - C_B) + r1 - r2
    dCC_dt = (1/tau) * (CCin - C_C) + r2
    dCD_dt = (1/tau) * (CDin - C_D) + r3

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]

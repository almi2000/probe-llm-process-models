def rhs(t, y, params):
    """
    Van de Vusse CSTR. Assumptions: constant volume/density, isothermal, perfect mixing.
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

    flow_term = F / V

    dC_A_dt = flow_term * (CAin - C_A) - k1 * C_A - 2 * k3 * C_A**2
    dC_B_dt = flow_term * (CBin - C_B) + k1 * C_A - k2 * C_B
    dC_C_dt = flow_term * (CCin - C_C) + k2 * C_B
    dC_D_dt = flow_term * (CDin - C_D) + k3 * C_A**2

    return [dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt]

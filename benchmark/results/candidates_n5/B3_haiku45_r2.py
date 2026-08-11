def rhs(t, y, params):
    """
    CSTR with reaction 2A -> B. r = k*C_A^2 (mol/(m^3 s)); A consumed 2*r, B produced r.
    Assumptions: isothermal, constant V and density, perfect mixing.
    """
    C_A, C_B = y
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    r = k * C_A**2

    dCA_dt = (F / V) * (CAin - C_A) - 2 * r
    dCB_dt = (F / V) * (CBin - C_B) + r

    return [dCA_dt, dCB_dt]

def rhs(t, y, params):
    """
    CSTR with reaction 2A -> B (second order in A).
    y = [C_A, C_B] (mol/m^3). r = k*C_A^2; A consumed 2*r, B produced r.
    """
    C_A, C_B = y
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    r = k * C_A**2
    dCAdt = (F/V) * (CAin - C_A) - 2*r
    dCBdt = (F/V) * (CBin - C_B) + r

    return [dCAdt, dCBdt]

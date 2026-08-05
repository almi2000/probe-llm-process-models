def rhs(t, y, params):
    # State vector y = [C_A, C_B, C_C, C_D] in mol/m^3
    C_A, C_B, C_C, C_D = y
    # Extract parameters
    F = params['F']  # m^3/s
    V = params['V']  # m^3
    k1 = params['k1']  # 1/s
    k2 = params['k2']  # 1/s
    k3 = params['k3']  # 1/(mol/m^3)/s
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3
    CCin = params['CCin']  # mol/m^3
    CDin = params['CDin']  # mol/m^3

    # Reaction rates
    r1 = k1 * C_A  # A -> B
    r2 = k2 * C_B  # B -> C
    r3 = k3 * C_A**2  # 2A -> D

    # Material balances (isothermal, perfectly mixed CSTR)
    # dC_A/dt = (F/V)*(CAin - C_A) - r1 + 2*r3
    # dC_B/dt = (F/V)*(CBin - C_B) + r1 - r2
    # dC_C/dt = (F/V)*(CCin - C_C) + r2
    # dC_D/dt = (F/V)*(CDin - C_D) + r3

    # Compute derivatives
    dC_A_dt = (F/V) * (CAin - C_A) - r1 + 2 * r3
    dC_B_dt = (F/V) * (CBin - C_B) + r1 - r2
    dC_C_dt = (F/V) * (CCin - C_C) + r2
    dC_D_dt = (F/V) * (CDin - C_D) + r3

    return [dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt]
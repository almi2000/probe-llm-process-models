def rhs(t, y, params):
    # Assumptions:
    # - Isothermal, constant volume V, constant density -> simple volumetric
    #   flow in/out, no volume change on reaction.
    # - Perfectly mixed CSTR: outlet concentrations = tank concentrations.
    # - Mass-action kinetics exactly as given.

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

    r1 = k1 * C_B**2   # 2B -> C + 2E
    r2 = k2 * C_A       # A -> E
    r3 = k3 * C_B        # B -> C + D
    r4 = k4 * C_B        # B -> A + D

    gen_A = -r2 + r4
    gen_B = -2.0 * r1 - r3 - r4
    gen_C = r1 + r3
    gen_D = r3 + r4
    gen_E = 2.0 * r1 + r2

    dCA_dt = (F / V) * (CAin - C_A) + gen_A
    dCB_dt = (F / V) * (CBin - C_B) + gen_B
    dCC_dt = (F / V) * (CCin - C_C) + gen_C
    dCD_dt = (F / V) * (CDin - C_D) + gen_D
    dCE_dt = (F / V) * (CEin - C_E) + gen_E

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]

def rhs(t, y, params):
    # Unpack state (mol/m^3), fixed order [C_A, C_B, C_C, C_D, C_E]
    C_A, C_B, C_C, C_D, C_E = y

    # Parameters (SI units)
    F = params['F']      # volumetric feed = outflow rate, m^3/s
    V = params['V']      # constant liquid volume, m^3
    k1 = params['k1']    # 2nd-order rate const for R1, m^3/(mol*s)
    k2 = params['k2']    # 1st-order rate const for R2, 1/s
    k3 = params['k3']    # 1st-order rate const for R3, 1/s
    k4 = params['k4']    # 1st-order rate const for R4, 1/s
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    CEin = params['CEin']

    # Assumptions:
    # - Isothermal, perfectly mixed, constant liquid density and constant V.
    # - Constant density + constant V  =>  volumetric outflow = inflow = F.
    # - Outlet concentrations equal reactor (well-mixed) concentrations.
    # - Reaction rates evaluated at current tank concentrations (mass-action).

    r1 = k1 * C_B**2   # R1: 2 B -> C + 2 E
    r2 = k2 * C_A      # R2: A -> E
    r3 = k3 * C_B      # R3: B -> C + D
    r4 = k4 * C_B      # R4: B -> A + D

    gen_A = -r2 + r4
    gen_B = -2.0 * r1 - r3 - r4
    gen_C = r1 + r3
    gen_D = r3 + r4
    gen_E = 2.0 * r1 + r2

    FV = F / V  # inverse residence time, 1/s

    dCA_dt = FV * (CAin - C_A) + gen_A
    dCB_dt = FV * (CBin - C_B) + gen_B
    dCC_dt = FV * (CCin - C_C) + gen_C
    dCD_dt = FV * (CDin - C_D) + gen_D
    dCE_dt = FV * (CEin - C_E) + gen_E

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]

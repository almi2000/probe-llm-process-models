def rhs(t, y, params):
    # Van de Vusse scheme in an isothermal, constant-volume, perfectly mixed CSTR.
    # Assumptions:
    #   - Constant liquid volume V (constant density, F_in = F_out = F).
    #   - Constant inlet flow rate F and inlet concentrations (CAin..CDin).
    #   - Isothermal => rate constants k1, k2, k3 are constant.
    #   - Reactions: A->B (r1=k1*CA), B->C (r2=k2*CB), 2A->D (r3=k3*CA^2);
    #     r3 consumes 2 mol A per 1 mol D formed.
    #   - SI units throughout; residence-time term is (F/V)*(C_in - C).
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

    tau_inv = F / V  # dilution rate (1/s)

    # Reaction rates
    r1 = k1 * C_A          # A -> B
    r2 = k2 * C_B          # B -> C
    r3 = k3 * C_A**2       # 2A -> D

    # Species balances (accumulation = inflow - outflow + generation)
    dCA = tau_inv * (CAin - C_A) - r1 - 2.0 * r3
    dCB = tau_inv * (CBin - C_B) + r1 - r2
    dCC = tau_inv * (CCin - C_C) + r2
    dCD = tau_inv * (CDin - C_D) + r3

    return [dCA, dCB, dCC, dCD]

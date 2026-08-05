def rhs(t, y, params):
    # State vector: y = [C_A, C_B, C_C, C_D] in mol/m^3
    C_A, C_B, C_C, C_D = y

    # Parameters (SI units)
    F    = params['F']      # volumetric feed flow rate, m^3/s
    V    = params['V']      # constant liquid volume, m^3
    k1   = params['k1']     # rate constant A->B, 1/s
    k2   = params['k2']     # rate constant B->C, 1/s
    k3   = params['k3']     # rate constant 2A->D, m^3/(mol*s)
    CAin = params['CAin']   # inlet concentration of A, mol/m^3
    CBin = params['CBin']   # inlet concentration of B, mol/m^3
    CCin = params['CCin']   # inlet concentration of C, mol/m^3
    CDin = params['CDin']   # inlet concentration of D, mol/m^3

    # Assumptions:
    # - Isothermal, perfectly mixed (outlet concentrations = tank concentrations).
    # - Constant density and constant volume V => volumetric outflow = inflow = F,
    #   so the dilution (residence) rate is F/V for every species.
    # - All three reactions are irreversible with the given rate laws.
    # - Rates: r1 = k1*C_A, r2 = k2*C_B, r3 = k3*C_A**2 (r3 is the rate of the
    #   reaction event 2A->D, consuming 2 mol A and producing 1 mol D per event).

    # Reaction rates
    r1 = k1 * C_A
    r2 = k2 * C_B
    r3 = k3 * C_A**2

    # Dilution rate
    D = F / V

    # Species balances (mol/m^3/s)
    dCA = D * (CAin - C_A) - r1 - 2.0 * r3   # A consumed by A->B and 2A->D
    dCB = D * (CBin - C_B) + r1 - r2         # B produced by A->B, consumed by B->C
    dCC = D * (CCin - C_C) + r2              # C produced by B->C
    dCD = D * (CDin - C_D) + r3              # D produced by 2A->D

    return [dCA, dCB, dCC, dCD]

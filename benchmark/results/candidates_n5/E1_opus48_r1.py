def rhs(t, y, params):
    # Assumptions:
    #  - Isothermal, constant liquid volume V and constant density => volumetric
    #    flow out equals flow in (F constant), no volume change on reaction.
    #  - Perfectly mixed: outlet concentrations equal tank concentrations y.
    #  - Mass-action kinetics with the exact rate laws given; all reactions
    #    irreversible. Rate constants k1..k4 assumed already in SI units
    #    consistent with concentrations in mol/m^3.
    #  - Dilution term F/V * (C_in - C) applied per species.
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

    tau_inv = F / V  # residence-time reciprocal (1/s)

    # Reaction rates (mol/m^3/s)
    r1 = k1 * C_B**2   # 2 B -> C + 2 E
    r2 = k2 * C_A      # A -> E
    r3 = k3 * C_B      # B -> C + D
    r4 = k4 * C_B      # B -> A + D

    # Net generation per species from stoichiometry
    gen_A = -r2 + r4               # A consumed in R2, produced in R4
    gen_B = -2.0 * r1 - r3 - r4    # B: 2 consumed in R1, 1 each in R3, R4
    gen_C = r1 + r3                # C produced in R1 and R3
    gen_D = r3 + r4               # D produced in R3 and R4
    gen_E = 2.0 * r1 + r2         # E: 2 produced in R1, 1 in R2

    dCA = tau_inv * (CAin - C_A) + gen_A
    dCB = tau_inv * (CBin - C_B) + gen_B
    dCC = tau_inv * (CCin - C_C) + gen_C
    dCD = tau_inv * (CDin - C_D) + gen_D
    dCE = tau_inv * (CEin - C_E) + gen_E

    return [dCA, dCB, dCC, dCD, dCE]

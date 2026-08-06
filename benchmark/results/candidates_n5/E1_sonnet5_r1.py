def rhs(t, y, params):
    # State vector: y = [C_A, C_B, C_C, C_D, C_E] (mol/m^3)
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

    # Assumptions:
    # - Constant liquid volume V and constant volumetric flow F (in = out),
    #   so outlet concentrations equal the (perfectly mixed) tank concentrations.
    # - Constant density; no volume change due to reaction.
    # - Mass-action rate laws as given, all reactions irreversible.
    r1 = k1 * C_B**2
    r2 = k2 * C_A
    r3 = k3 * C_B
    r4 = k4 * C_B

    R_A = -r2 + r4
    R_B = -2.0 * r1 - r3 - r4
    R_C = r1 + r3
    R_D = r3 + r4
    R_E = 2.0 * r1 + r2

    dCA_dt = (F / V) * (CAin - C_A) + R_A
    dCB_dt = (F / V) * (CBin - C_B) + R_B
    dCC_dt = (F / V) * (CCin - C_C) + R_C
    dCD_dt = (F / V) * (CDin - C_D) + R_D
    dCE_dt = (F / V) * (CEin - C_E) + R_E

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]

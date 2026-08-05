def rhs(t, y, params):
    # State: y = [C_A, C_B, C_C, C_D] (mol/m^3)
    # Assumptions:
    # - Constant liquid volume V and constant density -> volumetric outflow = F (no net volume change).
    # - Perfect mixing: outlet concentrations equal reactor (state) concentrations.
    # - Single inlet stream with flow rate F carrying CAin, CBin, CCin, CDin.
    # - Reaction rates (mol/(m^3 s)): r1 = k1*C_A (A->B), r2 = k2*C_B (B->C),
    #   r3 = k3*C_A**2 (2A->D, consuming A at rate 2*r3, producing D at rate r3).
    # - Reactions occur homogeneously in the liquid phase; k1, k2 have units 1/s,
    #   k3 has units m^3/(mol*s).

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

    r1 = k1 * C_A
    r2 = k2 * C_B
    r3 = k3 * C_A**2

    dCA_dt = (F / V) * (CAin - C_A) - r1 - 2.0 * r3
    dCB_dt = (F / V) * (CBin - C_B) + r1 - r2
    dCC_dt = (F / V) * (CCin - C_C) + r2
    dCD_dt = (F / V) * (CDin - C_D) + r3

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]

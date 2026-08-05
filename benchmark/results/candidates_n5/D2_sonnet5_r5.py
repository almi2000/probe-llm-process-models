def rhs(t, y, params):
    # y = [C_A, C_B, C_C, C_D] (mol/m^3)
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

    # Assumptions:
    # - Constant volume V and constant volumetric flow F in = F out (density constant).
    # - Perfect mixing: outlet concentrations equal reactor (tank) concentrations.
    # - Reaction rates: r1 = k1*C_A (A->B), r2 = k2*C_B (B->C), r3 = k3*C_A**2 (2A->D).
    # - Stoichiometry for r3: consumes A at rate 2*r3, produces D at rate r3.
    # - No volume change on reaction/mixing; single liquid phase, isothermal.

    tau = V / F

    r1 = k1 * C_A
    r2 = k2 * C_B
    r3 = k3 * C_A**2

    dCA_dt = (CAin - C_A) / tau - r1 - 2.0 * r3
    dCB_dt = (CBin - C_B) / tau + r1 - r2
    dCC_dt = (CCin - C_C) / tau + r2
    dCD_dt = (CDin - C_D) / tau + r3

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]

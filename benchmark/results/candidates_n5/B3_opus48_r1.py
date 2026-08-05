def rhs(t, y, params):
    # State: y = [C_A, C_B] in mol/m^3
    C_A, C_B = y

    F = params['F']        # volumetric flow rate [m^3/s]
    V = params['V']        # constant liquid volume [m^3]
    k = params['k']        # rate constant [m^3/(mol*s)] so that r = k*C_A^2 has units mol/(m^3*s)
    CAin = params['CAin']  # inlet concentration of A [mol/m^3]
    CBin = params['CBin']  # inlet concentration of B [mol/m^3]

    # Assumptions:
    # - Perfectly mixed, isothermal, constant density => constant V and constant
    #   volumetric flow (F_in = F_out = F), so residence time tau = V/F.
    # - Reaction 2A -> B with volumetric rate r = k*C_A^2 [mol reaction / (m^3*s)].
    #   Stoichiometry: 2 mol A consumed and 1 mol B produced per "mol of reaction",
    #   so the generation rates are R_A = -2*r and R_B = +1*r.
    # - Liquid-phase, constant volume: no accumulation term from volume change.

    r = k * C_A**2

    dCA_dt = F / V * (CAin - C_A) - 2.0 * r
    dCB_dt = F / V * (CBin - C_B) + 1.0 * r

    return [dCA_dt, dCB_dt]

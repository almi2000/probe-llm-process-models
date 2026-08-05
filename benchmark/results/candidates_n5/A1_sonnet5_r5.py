def rhs(t, y, params):
    # Assumptions:
    # - Constant liquid volume V (F_in = F_out = F), constant density.
    # - Perfect mixing: outlet concentrations equal reactor (tank) concentrations.
    # - Isothermal operation; rate constant k is constant.
    # - Single irreversible first-order reaction A -> B, rate r = k * C_A,
    #   with A consumed and B produced at the same molar rate (1:1 stoichiometry).
    # - No other inflow/outflow of mass besides the feed stream F with
    #   concentrations CAin, CBin; no side reactions.

    C_A, C_B = y

    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    r = k * C_A  # reaction rate of A -> B (mol/(m^3 s))

    dCA_dt = (F / V) * (CAin - C_A) - r
    dCB_dt = (F / V) * (CBin - C_B) + r

    return [dCA_dt, dCB_dt]

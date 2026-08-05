def rhs(t, y, params):
    # Assumptions:
    # - Constant liquid volume V (F_in = F_out = F), constant density.
    # - Perfect mixing: outlet concentrations equal reactor (tank) concentrations.
    # - Isothermal operation, so k is constant (no energy balance needed).
    # - Single irreversible first-order reaction A -> B, rate r = k * C_A,
    #   consuming A and producing B at the same molar rate (1:1 stoichiometry).
    # - No other inflow/outflow or side reactions of B other than generation from A.

    C_A, C_B = y

    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    r = k * C_A  # reaction rate (mol/(m^3 s)), first-order in C_A

    dCA_dt = (F / V) * (CAin - C_A) - r
    dCB_dt = (F / V) * (CBin - C_B) + r

    return [dCA_dt, dCB_dt]

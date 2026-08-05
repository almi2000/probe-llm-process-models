def rhs(t, y, params):
    # Assumptions:
    # - Constant liquid volume V (F_in = F_out = F, no volume change on reaction)
    # - Perfectly mixed CSTR: outlet concentrations equal reactor (bulk) concentrations
    # - Isothermal operation, constant density, constant physical properties
    # - Single irreversible first-order reaction A -> B, rate r = k * C_A (mol/(m^3 s))
    # - No other reactions, no mass transfer other than convective in/out flow
    # - Parameters F, V, k, CAin, CBin are constant in time (time-invariant, but
    #   function signature keeps them accessible via params dict for generality)

    C_A, C_B = y

    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    r = k * C_A  # reaction rate of A -> B, mol/(m^3 s)

    dCA_dt = (F / V) * (CAin - C_A) - r
    dCB_dt = (F / V) * (CBin - C_B) + r

    return [dCA_dt, dCB_dt]

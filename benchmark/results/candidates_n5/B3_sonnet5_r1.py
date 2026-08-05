def rhs(t, y, params):
    # Assumptions:
    # - Constant liquid volume V and constant density: volumetric outflow rate = F (same as inflow F).
    # - Perfect mixing: outlet concentrations equal reactor (bulk) concentrations.
    # - Reaction 2A -> B, irreversible, second order in A: reaction rate r = k*C_A**2
    #   (mol of "reaction events" per m^3 per s), so species rates are:
    #   d(C_A)/dt due to reaction = -2*r  (2 mol A consumed per mol reaction)
    #   d(C_B)/dt due to reaction = +1*r  (1 mol B produced per mol reaction)
    # - No other reactions, no mass transfer other than convective in/out flow.
    # - F, V, k, CAin, CBin are constant (time-invariant) SI-unit parameters.

    C_A, C_B = y

    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    r = k * C_A**2  # mol/(m^3*s), rate of reaction 2A -> B

    dCA_dt = (F / V) * (CAin - C_A) - 2.0 * r
    dCB_dt = (F / V) * (CBin - C_B) + 1.0 * r

    return [dCA_dt, dCB_dt]

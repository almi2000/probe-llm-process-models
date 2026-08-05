def rhs(t, y, params):
    # Assumptions:
    # - Constant liquid volume V and constant density => volumetric outflow = F (same as inflow F).
    # - Perfect mixing => outlet concentrations equal reactor (state) concentrations.
    # - Reaction 2A -> B, irreversible, second order in A: rate of reaction
    #   r = k * C_A**2 (mol reaction extent per m^3 per s).
    # - Stoichiometry: consumption of A occurs at 2*r, production of B occurs at 1*r.
    # - No other reactions, no mass transfer besides convection, isothermal.
    # - F, V, k, CAin, CBin are constant (or at least evaluable at time t) SI-unit scalars in params.

    C_A, C_B = y

    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    r = k * C_A**2  # mol/(m^3 s), extent of reaction rate

    dCA_dt = (F / V) * (CAin - C_A) - 2.0 * r
    dCB_dt = (F / V) * (CBin - C_B) + 1.0 * r

    return [dCA_dt, dCB_dt]

def rhs(t, y, params):
    # Assumptions:
    # - Constant liquid volume V and constant density: volumetric outflow = F (same as inflow).
    # - Perfect mixing: outlet concentrations equal reactor (state) concentrations.
    # - Isothermal, constant k.
    # - Reaction 2A -> B, second order in A: rate of reaction r = k*C_A**2 (mol reaction / m^3 / s).
    # - Stoichiometry: consumption of A is 2*r, production of B is 1*r.
    # - No other reactions, no volume change on reaction, single liquid phase.

    C_A, C_B = y
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    r = k * C_A**2  # mol reaction / (m^3 s)

    dCA_dt = (F / V) * (CAin - C_A) - 2.0 * r
    dCB_dt = (F / V) * (CBin - C_B) + r

    return [dCA_dt, dCB_dt]

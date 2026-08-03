def rhs(t, y, params):
    # Assumptions:
    # - Constant liquid volume V and constant density -> volumetric flow in = flow out = F.
    # - Perfect mixing: outlet concentrations equal in-tank concentrations C_A, C_B.
    # - Isothermal operation, so k is constant (no energy balance needed).
    # - Reaction 2A -> B with volumetric reaction rate r = k*C_A**2 (mol reaction / (m^3 s)).
    #   Stoichiometry: consumption of A = 2*r, production of B = 1*r.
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

def rhs(t, y, params):
    # Assumptions:
    # - Constant liquid volume V (inflow volumetric rate = outflow rate = F),
    #   consistent with constant density and constant V.
    # - Perfectly mixed, isothermal => k constant; outlet concentrations equal
    #   the in-tank concentrations C_A, C_B.
    # - Reaction 2A -> B with volumetric rate r = k*C_A**2 (mol reaction / m^3 / s).
    #   Stoichiometry: A-consumption rate = 2*r and B-production rate = +r.
    C_A, C_B = y
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    tau_inv = F / V              # 1/residence time (s^-1)
    r = k * C_A**2               # volumetric reaction rate (mol/m^3/s)

    dCA_dt = tau_inv * (CAin - C_A) - 2.0 * r
    dCB_dt = tau_inv * (CBin - C_B) + 1.0 * r

    return [dCA_dt, dCB_dt]

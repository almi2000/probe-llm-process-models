def rhs(t, y, params):
    # Assumptions:
    # - Constant liquid volume V (constant density, F_out = F_in = F).
    # - Perfectly mixed: outlet concentrations equal reactor concentrations C_A, C_B.
    # - Isothermal, constant k. Single inlet stream with F, CAin, CBin.
    # - Reaction 2A -> B, rate r = k*C_A**2 (mol reaction / m^3 / s).
    #   Stoichiometry: A consumed at 2*r, B produced at 1*r.
    C_A, C_B = y
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    r = k * C_A**2  # volumetric reaction rate (mol/m^3/s)

    tau_inv = F / V  # inverse residence time (1/s)

    dCA_dt = tau_inv * (CAin - C_A) - 2.0 * r
    dCB_dt = tau_inv * (CBin - C_B) + 1.0 * r

    return [dCA_dt, dCB_dt]

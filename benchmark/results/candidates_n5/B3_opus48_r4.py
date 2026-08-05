def rhs(t, y, params):
    # Assumptions:
    #  - Constant liquid volume V and constant density -> outlet volumetric
    #    flow rate equals inlet F (no volume change on reaction/mixing).
    #  - Perfectly mixed (outlet concentrations = tank concentrations C_A, C_B).
    #  - Isothermal, constant k. Rate of reaction r = k*C_A**2 (mol/(m^3 s)),
    #    where r is the rate of the reaction event 2A -> B.
    #  - Stoichiometry: A is consumed at 2*r, B is produced at 1*r.
    C_A, C_B = y
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    tau_inv = F / V  # inverse residence time (1/s)
    r = k * C_A**2   # reaction rate (mol of reaction per m^3 per s)

    dCA_dt = tau_inv * (CAin - C_A) - 2.0 * r
    dCB_dt = tau_inv * (CBin - C_B) + 1.0 * r

    return [dCA_dt, dCB_dt]

def rhs(t, y, params):
    # State vector y = [C_A, C_B] in mol/m^3.
    # Assumptions:
    #   - Constant liquid volume V (inflow rate = outflow rate = F), constant density.
    #   - Perfectly mixed CSTR: outlet concentrations equal reactor (bulk) concentrations.
    #   - Isothermal operation => k is constant.
    #   - Irreversible first-order reaction A -> B: rate r = k * C_A (mol/(m^3 s)),
    #     consuming A and producing B in 1:1 stoichiometry.
    #   - F, V, k, CAin, CBin given in consistent SI units (m^3/s, m^3, 1/s, mol/m^3).
    C_A, C_B = y
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    tau_inv = F / V  # inverse residence time (1/s)

    # Species balances (constant V, so dCi/dt = (F/V)*(Ci_in - Ci) +/- reaction)
    dCA_dt = tau_inv * (CAin - C_A) - k * C_A
    dCB_dt = tau_inv * (CBin - C_B) + k * C_A

    return [dCA_dt, dCB_dt]

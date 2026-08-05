def rhs(t, y, params):
    # Unpack state: concentrations in mol/m^3
    C_A, C_B = y

    # Parameters (SI units)
    F    = params['F']      # volumetric flow rate, m^3/s
    V    = params['V']      # reactor liquid volume, m^3 (constant)
    k    = params['k']      # first-order rate constant, 1/s
    CAin = params['CAin']   # inlet concentration of A, mol/m^3
    CBin = params['CBin']   # inlet concentration of B, mol/m^3

    # Assumptions:
    # - Perfectly mixed CSTR: outlet concentrations equal reactor (bulk) concentrations.
    # - Constant liquid volume V and constant density => outlet volumetric flow = inlet F.
    # - Isothermal operation => k is constant.
    # - Irreversible first-order reaction A -> B: rate r = k*C_A (mol/(m^3 s)).
    #   A is consumed at rate k*C_A; B is produced at the same rate (1:1 stoichiometry).

    tau_inv = F / V  # inverse residence time, 1/s

    dCA_dt = tau_inv * (CAin - C_A) - k * C_A
    dCB_dt = tau_inv * (CBin - C_B) + k * C_A

    return [dCA_dt, dCB_dt]

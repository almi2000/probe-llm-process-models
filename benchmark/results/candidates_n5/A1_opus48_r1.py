def rhs(t, y, params):
    # State: y = [C_A, C_B] in mol/m^3
    C_A, C_B = y

    # Parameters (SI units)
    F = params['F']        # volumetric flow rate, m^3/s
    V = params['V']        # constant liquid volume, m^3
    k = params['k']        # first-order rate constant, 1/s
    CAin = params['CAin']  # inlet concentration of A, mol/m^3
    CBin = params['CBin']  # inlet concentration of B, mol/m^3

    # Assumptions:
    # - Perfectly mixed CSTR: outlet concentrations equal reactor concentrations.
    # - Constant volume V and constant density => outlet volumetric flow = inlet F
    #   (F/V is the reciprocal residence time, same for A and B).
    # - Isothermal, constant k; irreversible first-order reaction A -> B:
    #   rate of consumption of A = k*C_A, equal rate of production of B (1:1 stoich).
    tau_inv = F / V  # 1/residence time, 1/s

    dCA_dt = tau_inv * (CAin - C_A) - k * C_A
    dCB_dt = tau_inv * (CBin - C_B) + k * C_A

    return [dCA_dt, dCB_dt]

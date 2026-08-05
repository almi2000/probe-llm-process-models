def rhs(t, y, params):
    # State: y = [C_A, C_B] in mol/m^3
    C_A, C_B = y

    # Parameters (SI units)
    F = params['F']        # volumetric flow rate, m^3/s (constant)
    V = params['V']        # liquid volume, m^3 (constant)
    k = params['k']        # first-order rate constant, 1/s
    CAin = params['CAin']  # inlet concentration of A, mol/m^3
    CBin = params['CBin']  # inlet concentration of B, mol/m^3

    # Assumptions:
    # - Perfectly mixed, isothermal CSTR; constant liquid density and volume V.
    # - Constant volumetric flow: because density is constant and V is constant,
    #   the outlet volumetric flow equals the inlet F (no volume accumulation).
    # - Irreversible first-order reaction A -> B: rate r = k*C_A (mol/(m^3 s)).
    # - Stoichiometry 1:1, so A consumed at rate r and B produced at rate r.
    # - Reactor contents (outlet) concentrations equal C_A, C_B (perfect mixing).

    tau_inv = F / V  # dilution rate, 1/s

    dCA_dt = tau_inv * (CAin - C_A) - k * C_A
    dCB_dt = tau_inv * (CBin - C_B) + k * C_A

    return [dCA_dt, dCB_dt]

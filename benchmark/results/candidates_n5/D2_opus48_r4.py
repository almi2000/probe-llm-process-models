def rhs(t, y, params):
    # Van de Vusse scheme in an isothermal, constant-volume, perfectly mixed CSTR.
    # State: y = [C_A, C_B, C_C, C_D] in mol/m^3.
    # Assumptions:
    #   - Constant liquid volume V and constant density => inlet and outlet
    #     volumetric flow are equal (F_in = F_out = F), so residence time tau = V/F.
    #   - Isothermal, perfectly mixed => outlet concentrations equal tank
    #     concentrations (y); rate constants k1,k2,k3 are constant.
    #   - Reactions: A->B (r1=k1*C_A), B->C (r2=k2*C_B), 2A->D (r3=k3*C_A**2).
    #   - Stoichiometry of the third reaction consumes 2 mol A per mol D formed.
    #   - All quantities in SI units; k1,k2 in 1/s, k3 in m^3/(mol*s).
    C_A, C_B, C_C, C_D = y

    F = params['F']
    V = params['V']
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']

    tau_inv = F / V  # 1/tau, dilution/space velocity

    # Reaction rates (mol/(m^3*s))
    r1 = k1 * C_A          # A -> B
    r2 = k2 * C_B          # B -> C
    r3 = k3 * C_A**2       # 2A -> D

    # Species balances: dCi/dt = (F/V)*(Ci_in - Ci) + sum(nu_ij * r_j)
    dC_A = tau_inv * (CAin - C_A) - r1 - 2.0 * r3   # A consumed by r1 and (2x) r3
    dC_B = tau_inv * (CBin - C_B) + r1 - r2         # B formed by r1, consumed by r2
    dC_C = tau_inv * (CCin - C_C) + r2              # C formed by r2
    dC_D = tau_inv * (CDin - C_D) + r3              # D formed by r3 (1 mol per r3)

    return [dC_A, dC_B, dC_C, dC_D]

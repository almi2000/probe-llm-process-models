def rhs(t, y, params):
    # State: y = [C_A, C_B, C_C, C_D] in mol/m^3, in this exact order.
    C_A, C_B, C_C, C_D = y

    # Parameters (SI units) from dict.
    F   = params['F']      # volumetric feed/outlet flow rate [m^3/s]
    V   = params['V']      # constant liquid volume [m^3]
    k1  = params['k1']     # A -> B rate constant [1/s]
    k2  = params['k2']     # B -> C rate constant [1/s]
    k3  = params['k3']     # 2A -> D rate constant [m^3/(mol*s)]
    CAin = params['CAin']  # inlet concentration of A [mol/m^3]
    CBin = params['CBin']  # inlet concentration of B [mol/m^3]
    CCin = params['CCin']  # inlet concentration of C [mol/m^3]
    CDin = params['CDin']  # inlet concentration of D [mol/m^3]

    # Assumptions:
    #  - Isothermal, perfectly mixed CSTR; constant liquid density and volume V.
    #  - Constant volume => inlet volumetric flow = outlet volumetric flow = F,
    #    so residence-time (dilution) term is (F/V)*(C_in - C) for each species.
    #  - Outlet concentrations equal in-tank concentrations (perfect mixing).
    #  - Three irreversible reactions:
    #       r1 = k1*C_A      (A -> B, first order in A)
    #       r2 = k2*C_B      (B -> C, first order in B)
    #       r3 = k3*C_A**2   (2A -> D, second order in A; 2 mol A consumed per mol D)
    tau_inv = F / V  # dilution rate [1/s]

    r1 = k1 * C_A
    r2 = k2 * C_B
    r3 = k3 * C_A**2

    dC_A = tau_inv * (CAin - C_A) - r1 - 2.0 * r3
    dC_B = tau_inv * (CBin - C_B) + r1 - r2
    dC_C = tau_inv * (CCin - C_C) + r2
    dC_D = tau_inv * (CDin - C_D) + r3

    return [dC_A, dC_B, dC_C, dC_D]

def rhs(t, y, params):
    # State vector: y = [C_A, C_B, C_C, C_D] in mol/m^3
    C_A, C_B, C_C, C_D = y

    # Unpack parameters (SI units)
    F    = params['F']      # volumetric feed/outlet flow rate [m^3/s]
    V    = params['V']      # constant liquid volume [m^3]
    k1   = params['k1']     # rate constant A -> B [1/s]
    k2   = params['k2']     # rate constant B -> C [1/s]
    k3   = params['k3']     # rate constant 2A -> D [m^3/(mol*s)]
    CAin = params['CAin']   # inlet concentration of A [mol/m^3]
    CBin = params['CBin']   # inlet concentration of B [mol/m^3]
    CCin = params['CCin']   # inlet concentration of C [mol/m^3]
    CDin = params['CDin']   # inlet concentration of D [mol/m^3]

    # Assumptions:
    #  - Isothermal, perfectly mixed CSTR; constant liquid density and volume V.
    #  - Constant volume => outlet volumetric flow equals inlet flow F,
    #    giving residence-time term (F/V)*(C_in - C) for each species.
    #  - Reaction rates (mol/m^3/s): r1 = k1*C_A, r2 = k2*C_B, r3 = k3*C_A**2.
    #  - Stoichiometry: A consumed by r1 and by 2*r3 (2A -> D, two A per D);
    #    B produced by r1, consumed by r2; C produced by r2; D produced by r3.
    tau_inv = F / V

    r1 = k1 * C_A
    r2 = k2 * C_B
    r3 = k3 * C_A**2

    dCA = tau_inv * (CAin - C_A) - r1 - 2.0 * r3
    dCB = tau_inv * (CBin - C_B) + r1 - r2
    dCC = tau_inv * (CCin - C_C) + r2
    dCD = tau_inv * (CDin - C_D) + r3

    return [dCA, dCB, dCC, dCD]

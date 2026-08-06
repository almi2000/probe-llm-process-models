def rhs(t, y, params):
    # Unpack state vector: concentrations in mol/m^3, order [C_A, C_B, C_C, C_D, C_E]
    C_A, C_B, C_C, C_D, C_E = y

    F   = params['F']    # volumetric flow rate [m^3/s]
    V   = params['V']    # constant liquid volume [m^3]
    k1  = params['k1']   # rate constant R1 [m^3/(mol.s)] (second order in B)
    k2  = params['k2']   # rate constant R2 [1/s] (first order in A)
    k3  = params['k3']   # rate constant R3 [1/s] (first order in B)
    k4  = params['k4']   # rate constant R4 [1/s] (first order in B)
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    CEin = params['CEin']

    # Assumptions:
    #  - Isothermal, perfectly mixed, constant liquid volume V.
    #  - Constant liquid density => volumetric inflow = outflow = F.
    #  - Outlet concentrations equal in-tank concentrations (ideal CSTR).
    #  - Mass-action kinetics with rate laws exactly as given.

    r1 = k1 * C_B**2   # R1: 2B -> C + 2E
    r2 = k2 * C_A      # R2: A  -> E
    r3 = k3 * C_B      # R3: B  -> C + D
    r4 = k4 * C_B      # R4: B  -> A + D

    tau_inv = F / V    # dilution rate [1/s]

    gen_A = -r2 + r4
    gen_B = -2.0 * r1 - r3 - r4
    gen_C = r1 + r3
    gen_D = r3 + r4
    gen_E = 2.0 * r1 + r2

    dCA = tau_inv * (CAin - C_A) + gen_A
    dCB = tau_inv * (CBin - C_B) + gen_B
    dCC = tau_inv * (CCin - C_C) + gen_C
    dCD = tau_inv * (CDin - C_D) + gen_D
    dCE = tau_inv * (CEin - C_E) + gen_E

    return [dCA, dCB, dCC, dCD, dCE]

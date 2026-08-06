def rhs(t, y, params):
    # Assumptions:
    #  - Isothermal, perfectly mixed CSTR, constant liquid volume V.
    #  - Constant density and constant volumetric flow F (F_in = F_out = F),
    #    so residence-time term is (F/V)*(C_in - C).
    #  - Mass-action kinetics with the rate laws exactly as given.
    C_A, C_B, C_C, C_D, C_E = y

    F  = params['F']
    V  = params['V']
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    k4 = params['k4']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    CEin = params['CEin']

    tau_inv = F / V  # 1/residence time

    r1 = k1 * C_B**2
    r2 = k2 * C_A
    r3 = k3 * C_B
    r4 = k4 * C_B

    gen_A = -r2 + r4                 # R2 consumes A, R4 produces A
    gen_B = -2.0 * r1 - r3 - r4      # R1 consumes 2 B, R3 and R4 consume 1 B each
    gen_C = r1 + r3                  # R1 and R3 each produce 1 C
    gen_D = r3 + r4                  # R3 and R4 each produce 1 D
    gen_E = 2.0 * r1 + r2           # R1 produces 2 E, R2 produces 1 E

    dCA = tau_inv * (CAin - C_A) + gen_A
    dCB = tau_inv * (CBin - C_B) + gen_B
    dCC = tau_inv * (CCin - C_C) + gen_C
    dCD = tau_inv * (CDin - C_D) + gen_D
    dCE = tau_inv * (CEin - C_E) + gen_E

    return [dCA, dCB, dCC, dCD, dCE]

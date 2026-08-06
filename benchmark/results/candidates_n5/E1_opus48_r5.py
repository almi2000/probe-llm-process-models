def rhs(t, y, params):
    # Assumptions:
    # - Isothermal, perfectly mixed, constant liquid volume V and constant density.
    # - Constant volumetric flow rate F (density constant => F_in = F_out = F).
    # - Liquid-phase reactions; rate laws exactly as given (mass-action).
    # - Residence-time term for each species: (F/V)*(C_in - C).
    C_A, C_B, C_C, C_D, C_E = y

    F = params['F']
    V = params['V']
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

    RA = -r2 + r4                 # A: consumed in R2, produced in R4
    RB = -2.0 * r1 - r3 - r4      # B: 2 consumed in R1, 1 each in R3, R4
    RC = r1 + r3                  # C: produced in R1 and R3
    RD = r3 + r4                  # D: produced in R3 and R4
    RE = 2.0 * r1 + r2            # E: 2 produced in R1, 1 in R2

    dCA = tau_inv * (CAin - C_A) + RA
    dCB = tau_inv * (CBin - C_B) + RB
    dCC = tau_inv * (CCin - C_C) + RC
    dCD = tau_inv * (CDin - C_D) + RD
    dCE = tau_inv * (CEin - C_E) + RE

    return [dCA, dCB, dCC, dCD, dCE]

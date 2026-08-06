def rhs(t, y, params):
    # Assumptions:
    # - Constant volume V, constant volumetric flow F in = flow out (steady liquid density).
    # - Mass-action rate laws exactly as given.
    # - CSTR: dCi/dt = (F/V)*(Ci_in - Ci) + net generation rate of species i.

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

    r1 = k1 * C_B**2
    r2 = k2 * C_A
    r3 = k3 * C_B
    r4 = k4 * C_B

    tau_inv = F / V

    dA_dt = tau_inv * (CAin - C_A) + (-r2 + r4)
    dB_dt = tau_inv * (CBin - C_B) + (-2.0 * r1 - r3 - r4)
    dC_dt = tau_inv * (CCin - C_C) + (r1 + r3)
    dD_dt = tau_inv * (CDin - C_D) + (r3 + r4)
    dE_dt = tau_inv * (CEin - C_E) + (2.0 * r1 + r2)

    return [dA_dt, dB_dt, dC_dt, dD_dt, dE_dt]

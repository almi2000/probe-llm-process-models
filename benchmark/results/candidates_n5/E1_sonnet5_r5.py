def rhs(t, y, params):
    # Assumptions:
    # - Constant liquid volume V and constant density -> constant volumetric
    #   flow rate F in = F out = F.
    # - Perfectly mixed, isothermal CSTR: outlet concentrations equal
    #   in-tank concentrations.
    # - Mass-action kinetics as given; k1: m^3/(mol s), k2,k3,k4: 1/s.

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

    dA = (F / V) * (CAin - C_A) + (-r2 + r4)
    dB = (F / V) * (CBin - C_B) + (-2.0 * r1 - r3 - r4)
    dC = (F / V) * (CCin - C_C) + (r1 + r3)
    dD = (F / V) * (CDin - C_D) + (r3 + r4)
    dE = (F / V) * (CEin - C_E) + (2.0 * r1 + r2)

    return [dA, dB, dC, dD, dE]

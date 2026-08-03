def rhs(t, y, params):
    # Assuming constant inlet flow rates and no mass transport limitations
    F = params['F']
    CAin = params['CAin']
    CBin = params['CBin']

    # Volumetric reaction rate is given by the second-order reaction equation
    k = params['k']
    C_A = y[0]
    r = k * C_A ** 2

    # Assuming constant density and no changes in liquid volume over time
    dV_dt = 0

    # Material balance for species A: dC_A/dt = (inlet flow rate - reaction rate) / V
    dC_A_dt = (F * CAin - r) / params['V']

    # Material balance for species B: dC_B/dt = reaction rate / V
    dC_B_dt = r / params['V']

    return [dC_A_dt, dC_B_dt]
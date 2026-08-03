def rhs(t, y, params):
    # Assumption: constant liquid density rho (not explicitly given in problem)
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    C_A, C_B, V = y
    dC_A_dt = -k * C_A  # rate of species A consumption
    dC_B_dt = k * C_A  # rate of species B formation
    dV_dt = Fin  # volumetric flow rate

    return [dC_A_dt, dC_B_dt, dV_dt]
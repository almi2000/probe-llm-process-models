def rhs(t, y, params):
    # State vector: y = [C_A, C_B, V]
    C_A, C_B, V = y
    Fin = params['Fin']  # m^3/s
    k = params['k']      # 1/s
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3

    # Assumptions:
    # - Perfect mixing and isothermal conditions
    # - Constant liquid density (so volume change due to feed is accounted for)
    # - No outflow, so volume increases with feed
    # - Reaction A -> B is irreversible and first-order: dC_A/dt = -k*C_A
    # - Mass balance for A: d(C_A*V)/dt = Fin*CAin - k*C_A*V + (dC_A/dt)*V
    #   => dC_A/dt = (Fin*CAin/V) - k*C_A
    # - Mass balance for B: d(C_B*V)/dt = k*C_A*V - 0 (no input B, no outflow)
    #   => dC_B/dt = k*C_A + (CBin*Fin)/V - (dC_B/dt)*V? Wait — correction:
    #   Since B is produced from A and no outflow, and feed has CBin:
    #   dC_B/dt = k*C_A + (CBin*Fin)/V
    # - dV/dt = Fin (since no outflow)

    dC_A_dt = (Fin * CAin) / V - k * C_A
    dC_B_dt = k * C_A + (Fin * CBin) / V
    dV_dt = Fin

    return [dC_A_dt, dC_B_dt, dV_dt]
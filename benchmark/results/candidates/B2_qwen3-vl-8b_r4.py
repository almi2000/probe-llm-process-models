def rhs(t, y, params):
    # State vector: y = [C_A, C_B, V]
    C_A, C_B, V = y
    Fin = params['Fin']  # m^3/s
    k = params['k']      # 1/s
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3

    # Assumptions:
    # - Perfect mixing and isothermal conditions.
    # - Constant liquid density (so volume change is solely due to feed addition).
    # - No outflow, so volume increases linearly with feed.
    # - Reaction: A -> B, irreversible, first-order, rate = k * C_A.
    # - Mass balance for A: d(C_A * V)/dt = Fin * CAin - k * C_A * V
    #   => dC_A/dt = (Fin/V) * CAin - k * C_A
    # - Mass balance for B: d(C_B * V)/dt = k * C_A * V - 0 (no other sources/sinks)
    #   => dC_B/dt = k * C_A + (Fin/V) * CBin
    # - Volume: dV/dt = Fin

    dC_A_dt = (Fin / V) * CAin - k * C_A
    dC_B_dt = k * C_A + (Fin / V) * CBin
    dV_dt = Fin

    return [dC_A_dt, dC_B_dt, dV_dt]
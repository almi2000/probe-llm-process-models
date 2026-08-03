def rhs(t, y, params):
    # State vector: y = [C_A, C_B, V]
    C_A, C_B, V = y
    Fin = params['Fin']  # m^3/s
    k = params['k']      # 1/s
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3

    # Assumptions:
    # - Perfect mixing and isothermal conditions
    # - Constant liquid density => volume change only due to feed
    # - Reaction A -> B is irreversible and first-order: dC_A/dt = -k*C_A
    # - No outflow, so volume increases at rate Fin
    # - Mass balance for A: d(C_A*V)/dt = Fin*CAin - k*C_A*V
    # - Mass balance for B: d(C_B*V)/dt = k*C_A*V + Fin*CBin
    # - Volume: dV/dt = Fin

    dC_A_dt = (-k * C_A * V + Fin * CAin) / V
    dC_B_dt = (k * C_A * V + Fin * CBin) / V
    dV_dt = Fin

    return [dC_A_dt, dC_B_dt, dV_dt]
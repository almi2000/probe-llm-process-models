def rhs(t, y, params):
    # State: y = [C_A, C_B, V] with C in mol/m^3, V in m^3
    C_A, C_B, V = y
    Fin  = params['Fin']    # inlet volumetric flow rate [m^3/s]
    k    = params['k']      # first-order rate constant [1/s]
    CAin = params['CAin']   # inlet concentration of A [mol/m^3]
    CBin = params['CBin']   # inlet concentration of B [mol/m^3]

    # Assumptions:
    # - Perfectly mixed, isothermal, constant liquid density.
    # - No outflow -> volume grows: dV/dt = Fin (density constant, so
    #   volumetric flows add directly; no volume change on mixing/reaction).
    # - Irreversible first-order reaction A -> B, rate r = k*C_A [mol/(m^3 s)].
    # - Species balance on a variable-volume (semi-batch) reactor:
    #     d(V*C_i)/dt = Fin*Ci_in + V*(generation of i)
    #   Expanding d(V*C_i)/dt = V*dCi/dt + C_i*dV/dt and using dV/dt = Fin:
    #     dCi/dt = (Fin/V)*(Ci_in - C_i) + (generation of i)

    dV_dt  = Fin
    r      = k * C_A  # reaction rate [mol/(m^3 s)]

    dCA_dt = (Fin / V) * (CAin - C_A) - r      # A consumed by reaction
    dCB_dt = (Fin / V) * (CBin - C_B) + r      # B produced by reaction

    return [dCA_dt, dCB_dt, dV_dt]

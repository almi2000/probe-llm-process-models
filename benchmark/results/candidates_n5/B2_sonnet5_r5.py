def rhs(t, y, params):
    # y = [C_A, C_B, V]
    C_A, C_B, V = y

    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # Assumptions:
    # - Perfectly mixed, isothermal semi-batch reactor, no outflow (only inflow Fin).
    # - Constant liquid density => volume balance dV/dt = Fin (pure volumetric dilution/addition).
    # - Overall mass/volume balance: dV/dt = Fin
    # - Species balance (mol balance divided by V, using product rule since V changes with time):
    #     d(C_A*V)/dt = Fin*CAin - k*C_A*V
    #     d(C_B*V)/dt = Fin*CBin + k*C_A*V
    #   Expanding via product rule and substituting dV/dt = Fin gives:
    #     dC_A/dt = (Fin/V)*(CAin - C_A) - k*C_A
    #     dC_B/dt = (Fin/V)*(CBin - C_B) + k*C_A
    # - Reaction A -> B is irreversible, first-order in C_A, with rate r = k*C_A.
    # - V > 0 assumed (starts at initial liquid volume V0 > 0 and only increases).

    dV_dt = Fin
    dCA_dt = (Fin / V) * (CAin - C_A) - k * C_A
    dCB_dt = (Fin / V) * (CBin - C_B) + k * C_A

    return [dCA_dt, dCB_dt, dV_dt]

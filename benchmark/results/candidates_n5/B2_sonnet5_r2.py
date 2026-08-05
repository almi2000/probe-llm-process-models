def rhs(t, y, params):
    # y = [C_A, C_B, V]
    C_A, C_B, V = y

    Fin = params["Fin"]
    k = params["k"]
    CAin = params["CAin"]
    CBin = params["CBin"]

    # Assumptions:
    # - Perfectly mixed, isothermal semi-batch reactor, no outflow (V increases over time).
    # - Constant liquid density -> volumetric balance: dV/dt = Fin (no volume contraction/expansion from reaction).
    # - Species mole balances: d(C_i*V)/dt = Fin*C_i,in + r_i*V, expanded via product rule
    #   and combined with dV/dt = Fin to give dC_i/dt = (Fin/V)*(C_i,in - C_i) + r_i.
    # - Reaction A -> B is irreversible, first order in A: rate of consumption of A = k*C_A,
    #   rate of formation of B = k*C_A (1:1 stoichiometry).
    # - No inlet concentration of a species other than via feed stream CAin, CBin (feed is the only source term).
    # - V > 0 assumed (division by V valid); reactor starts with V > 0 liquid already present.

    dV_dt = Fin

    dCA_dt = (Fin / V) * (CAin - C_A) - k * C_A
    dCB_dt = (Fin / V) * (CBin - C_B) + k * C_A

    return [dCA_dt, dCB_dt, dV_dt]

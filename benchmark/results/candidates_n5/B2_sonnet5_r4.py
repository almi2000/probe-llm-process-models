def rhs(t, y, params):
    # State vector: y = [C_A, C_B, V]
    C_A, C_B, V = y

    Fin = params["Fin"]      # inlet volumetric flow rate [m^3/s]
    k = params["k"]          # first-order rate constant [1/s]
    CAin = params["CAin"]    # inlet concentration of A [mol/m^3]
    CBin = params["CBin"]    # inlet concentration of B [mol/m^3]

    # Assumptions:
    # - Perfectly mixed, isothermal semi-batch reactor (no outflow).
    # - Constant liquid density -> volume balance: dV/dt = Fin (pure accumulation).
    # - Single irreversible first-order reaction A -> B, rate r = k*C_A,
    #   consuming A and producing B at the same molar rate (1:1 stoichiometry).
    # - Species mole balances (constant-density, varying-volume CSTR/semi-batch form):
    #     d(C_A)/dt = Fin/V*(CAin - C_A) - k*C_A
    #     d(C_B)/dt = Fin/V*(CBin - C_B) + k*C_A
    #   obtained from d(V*C_i)/dt = Fin*C_i,in + V*r_i, expanded via product rule
    #   and dV/dt = Fin.
    # - V assumed > 0 throughout integration (division by V).

    dV_dt = Fin

    dCA_dt = Fin / V * (CAin - C_A) - k * C_A
    dCB_dt = Fin / V * (CBin - C_B) + k * C_A

    return [dCA_dt, dCB_dt, dV_dt]

def rhs(t, y, params):
    # State vector: y = [C_A, C_B, V]
    C_A, C_B, V = y

    Fin = params["Fin"]      # inlet volumetric flow rate [m^3/s], constant
    k = params["k"]          # first-order rate constant [1/s]
    CAin = params["CAin"]    # inlet concentration of A [mol/m^3]
    CBin = params["CBin"]    # inlet concentration of B [mol/m^3]

    # Assumptions:
    # - Perfectly mixed, isothermal reactor -> k constant, reaction rate = k*C_A
    #   evaluated at the bulk (=outlet, but there is no outlet stream) concentration.
    # - Constant liquid density -> volume balance: dV/dt = Fin (no outflow).
    # - Species mass balances for a semi-batch reactor (no outflow term):
    #   d(V*C_A)/dt = Fin*CAin - k*C_A*V
    #   d(V*C_B)/dt = Fin*CBin + k*C_A*V
    #   Expanding via product rule and substituting dV/dt = Fin gives the
    #   concentration ODEs below (dividing out V).
    # - A -> B irreversible, first order in C_A only; stoichiometry 1:1.
    # - Fin, CAin, CBin are constant in time (could be made time-dependent
    #   by evaluating params or a lookup at time t if needed).
    # - V > 0 at all times (starts from a positive initial liquid volume).

    r = k * C_A  # reaction rate [mol/(m^3 s)]

    dV_dt = Fin

    dCA_dt = (Fin * (CAin - C_A)) / V - r
    dCB_dt = (Fin * (CBin - C_B)) / V + r

    return [dCA_dt, dCB_dt, dV_dt]

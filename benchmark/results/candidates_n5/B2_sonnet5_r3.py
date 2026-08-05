def rhs(t, y, params):
    # State: y = [C_A, C_B, V]
    C_A, C_B, V = y

    Fin = params["Fin"]      # inlet volumetric flow rate (m^3/s), constant
    k = params["k"]          # first-order rate constant (1/s)
    CAin = params["CAin"]    # inlet concentration of A (mol/m^3)
    CBin = params["CBin"]    # inlet concentration of B (mol/m^3)

    # Assumptions:
    # - Perfectly mixed, isothermal reactor -> reaction rate r = k*C_A everywhere,
    #   and outlet/tank concentrations equal C_A, C_B.
    # - No outflow stream (semi-batch): dV/dt = Fin (constant), V increases monotonically.
    # - Constant liquid density -> volume balance is purely additive (no density
    #   correction terms needed); component balances use the general
    #   d(V*C_i)/dt = Fin*Ci_in - Fin*0 (no outlet) + V*r_i form, expanded via
    #   product rule and dV/dt = Fin to isolate dC_i/dt.
    # - Irreversible first-order reaction A -> B: rate of consumption of A is k*C_A,
    #   rate of formation of B is k*C_A (1:1 stoichiometry).
    # - Fin, CAin, CBin, k, and density are constant in time.

    dVdt = Fin

    # Mole balance on A: d(V*C_A)/dt = Fin*CAin - V*k*C_A
    # => V*dC_A/dt + C_A*dV/dt = Fin*CAin - V*k*C_A
    # => dC_A/dt = (Fin*(CAin - C_A) - V*k*C_A) / V
    dCAdt = (Fin * (CAin - C_A) - V * k * C_A) / V

    # Mole balance on B: d(V*C_B)/dt = Fin*CBin + V*k*C_A
    # => dC_B/dt = (Fin*(CBin - C_B) + V*k*C_A) / V
    dCBdt = (Fin * (CBin - C_B) + V * k * C_A) / V

    return [dCAdt, dCBdt, dVdt]

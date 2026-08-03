def rhs(t, y, params):
    # State: y = [C_A, C_B, V]  (mol/m^3, mol/m^3, m^3)
    C_A, C_B, V = y

    Fin  = params['Fin']    # inlet volumetric flow rate [m^3/s]
    k    = params['k']      # first-order rate constant [1/s]
    CAin = params['CAin']   # inlet concentration of A [mol/m^3]
    CBin = params['CBin']   # inlet concentration of B [mol/m^3]

    # Assumptions:
    # - Perfectly mixed, isothermal -> uniform C_A, C_B; k constant.
    # - Constant liquid density and no outflow -> dV/dt = Fin (volumes additive).
    # - Irreversible first-order reaction A -> B: r = k*C_A, consuming A and producing B 1:1.
    # - V > 0 for t >= 0 (initial charge present).

    dVdt = Fin

    # Component mole balances d(C*V)/dt, expanded with dV/dt = Fin:
    dC_A = Fin * (CAin - C_A) / V - k * C_A
    dC_B = Fin * (CBin - C_B) / V + k * C_A

    return [dC_A, dC_B, dVdt]

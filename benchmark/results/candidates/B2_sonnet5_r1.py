def rhs(t, y, params):
    # State: y = [C_A, C_B, V]
    # Assumptions:
    #  - Constant liquid density => dV/dt = Fin (no outflow, V grows linearly).
    #  - Perfect mixing: reactor concentrations C_A, C_B uniform.
    #  - Reaction A -> B irreversible, first order in C_A: r = k * C_A, 1:1 stoichiometry.
    #  - Species mole balances d(V*C_i)/dt = Fin*C_i,in + gen*V, expanded via product rule
    #    using dV/dt = Fin to isolate dC_i/dt.
    #  - V(0) > 0; Fin, k, CAin, CBin constants (SI units).
    C_A, C_B, V = y

    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    dVdt = Fin

    r = k * C_A  # reaction rate of A consumption (mol/(m^3 s))

    dCAdt = (Fin / V) * (CAin - C_A) - r
    dCBdt = (Fin / V) * (CBin - C_B) + r

    return [dCAdt, dCBdt, dVdt]

def rhs(t, y, params):
    # State: y = [C_A, C_B, V] with C in mol/m^3, V in m^3
    C_A, C_B, V = y

    # Parameters (SI units)
    Fin = params['Fin']    # inlet volumetric flow rate, m^3/s
    k = params['k']        # first-order rate constant, 1/s
    CAin = params['CAin']  # inlet concentration of A, mol/m^3
    CBin = params['CBin']  # inlet concentration of B, mol/m^3

    # Assumptions:
    #  - Perfectly mixed, isothermal, constant liquid density.
    #  - Constant Fin, no outflow => V grows as dV/dt = Fin
    #    (volumetric additivity of mixing holds with constant density).
    #  - Irreversible first-order reaction A -> B: r = k*C_A (mol A consumed
    #    per volume per time), producing B at the same molar rate.
    #  - Component mole balance in a variable-volume vessel:
    #      d(V*C)/dt = Fin*Cin + V*(generation).  Expanding with dV/dt = Fin
    #      and dividing by V gives the concentration derivatives below; the
    #      Fin/V term captures dilution by the incoming feed.

    dV_dt = Fin

    # d(C_A)/dt = (Fin/V)*(CAin - C_A) - k*C_A
    dCA_dt = (Fin / V) * (CAin - C_A) - k * C_A

    # d(C_B)/dt = (Fin/V)*(CBin - C_B) + k*C_A
    dCB_dt = (Fin / V) * (CBin - C_B) + k * C_A

    return [dCA_dt, dCB_dt, dV_dt]

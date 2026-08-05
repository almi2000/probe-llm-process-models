def rhs(t, y, params):
    # State vector y = [C_A, C_B, V]
    C_A, C_B, V = y

    # Parameters (SI units)
    Fin = params['Fin']    # inlet volumetric flow rate [m^3/s]
    k = params['k']        # first-order rate constant [1/s]
    CAin = params['CAin']  # inlet concentration of A [mol/m^3]
    CBin = params['CBin']  # inlet concentration of B [mol/m^3]

    # Assumptions:
    # - Perfectly mixed, isothermal -> k constant, concentrations uniform.
    # - Constant liquid density and constant partial molar volumes, so
    #   volumes are additive and dV/dt = Fin (no outflow, semi-batch).
    # - Irreversible first-order reaction A -> B: r = k*C_A [mol/(m^3 s)],
    #   consuming A and producing B stoichiometrically 1:1.
    # - Reaction causes no net volume change (constant density assumption).
    #
    # Species mole balance on a variable-volume CSTR-type vessel:
    #   d(V*C_i)/dt = Fin*C_i,in + V*(generation_i)
    # Expanding d(V*C_i)/dt = V*dC_i/dt + C_i*dV/dt with dV/dt = Fin gives:
    #   dC_i/dt = (Fin/V)*(C_i,in - C_i) + generation_i

    dV_dt = Fin

    dCA_dt = (Fin / V) * (CAin - C_A) - k * C_A
    dCB_dt = (Fin / V) * (CBin - C_B) + k * C_A

    return [dCA_dt, dCB_dt, dV_dt]

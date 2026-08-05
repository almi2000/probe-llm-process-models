def rhs(t, y, params):
    """
    Calculates the time derivatives for a semi-batch stirred reactor.

    Assumptions:
    1.  Perfectly mixed: Concentrations are uniform throughout the reactor.
    2.  Isothermal: The reaction rate constant 'k' is constant.
    3.  Constant liquid density: Volumetric flow rates are additive, and the
        reaction does not cause a significant change in volume.
    4.  Irreversible first-order reaction A -> B: The rate of consumption of A
        is r_A = k * C_A, and the rate of generation of B is r_B = k * C_A.
    5.  No outflow: The liquid volume in the reactor increases only due to the feed.
    6.  Constant feed volumetric flow rate (Fin) and inlet concentrations (CAin, CBin).
    7.  Initial volume V is non-zero, ensuring no division by zero in concentration derivatives.

    Parameters:
    t : float
        Current time (s).
    y : list or array_like
        Current state vector [C_A, C_B, V].
        C_A : Concentration of species A (mol/m^3).
        C_B : Concentration of species B (mol/m^3).
        V   : Liquid volume in the reactor (m^3).
    params : dict
        Dictionary of parameters with the following keys:
        'Fin'  : Volumetric feed flow rate (m^3/s).
        'k'    : Reaction rate constant for A -> B (1/s).
        'CAin' : Inlet concentration of species A in the feed (mol/m^3).
        'CBin' : Inlet concentration of species B in the feed (mol/m^3).

    Returns:
    list
        Time derivatives [dC_A/dt, dC_B/dt, dV/dt].
    """
    # Unpack the state vector
    C_A, C_B, V = y

    # Unpack parameters
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # --- Differential equations ---

    # 1. Volume balance (dV/dt)
    # Since there is no outflow, the volume increases solely by the inflow rate.
    dVdt = Fin

    # 2. Species A mole balance (dC_A/dt)
    # General mole balance: d(V*C_A)/dt = Fin*CAin - r_A*V
    # Expanding d(V*C_A)/dt = V*dC_A/dt + C_A*dV/dt
    # So, V*dC_A/dt + C_A*dV/dt = Fin*CAin - k*C_A*V
    # Substituting dV/dt = Fin:
    # V*dC_A/dt + C_A*Fin = Fin*CAin - k*C_A*V
    # V*dC_A/dt = Fin*CAin - C_A*Fin - k*C_A*V
    dCAdt = (Fin * (CAin - C_A) - k * C_A * V) / V

    # 3. Species B mole balance (dC_B/dt)
    # General mole balance: d(V*C_B)/dt = Fin*CBin + r_B*V
    # Expanding d(V*C_B)/dt = V*dC_B/dt + C_B*dV/dt
    # So, V*dC_B/dt + C_B*dV/dt = Fin*CBin + k*C_A*V
    # Substituting dV/dt = Fin:
    # V*dC_B/dt + C_B*Fin = Fin*CBin + k*C_A*V
    # V*dC_B/dt = Fin*CBin - C_B*Fin + k*C_A*V
    dCBdt = (Fin * (CBin - C_B) + k * C_A * V) / V

    return [dCAdt, dCBdt, dVdt]
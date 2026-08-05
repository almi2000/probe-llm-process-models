def rhs(t, y, params):
    """
    Calculates the time derivatives for a semi-batch stirred reactor.

    Assumptions:
    1.  Perfectly mixed reactor: Concentrations are uniform throughout the reactor.
    2.  Isothermal operation: Reaction rate constant 'k' is constant.
    3.  Constant liquid density: Volumetric flow rates are additive, and volume changes
        are solely due to inflow/outflow.
    4.  Irreversible first-order reaction: A -> B, with rate = k * C_A.
    5.  No outflow: The liquid volume increases only due to the feed.
    6.  Constant feed volumetric flow rate (Fin) and inlet concentrations (CAin, CBin).

    Parameters:
    t : float
        Current time (s). (Not explicitly used in this time-invariant system, but required by solve_ivp).
    y : list or array
        Current state vector [C_A, C_B, V].
        C_A (mol/m^3): Concentration of species A.
        C_B (mol/m^3): Concentration of species B.
        V (m^3): Liquid volume in the reactor.
    params : dict
        Dictionary of parameters with keys:
        'Fin' (m^3/s): Volumetric feed flow rate.
        'k' (1/s): Reaction rate constant for A -> B.
        'CAin' (mol/m^3): Inlet concentration of species A in the feed.
        'CBin' (mol/m^3): Inlet concentration of species B in the feed.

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

    # 1. Volume balance: dV/dt
    # Since there is inflow (Fin) and no outflow, the volume simply increases with Fin.
    dV_dt = Fin

    # 2. Species A mole balance: d(C_A*V)/dt
    # d(C_A*V)/dt = Fin*CAin - (rate of A consumed by reaction)
    # d(C_A*V)/dt = Fin*CAin - k*C_A*V
    # Using product rule: V*dC_A/dt + C_A*dV/dt = Fin*CAin - k*C_A*V
    # Substitute dV/dt = Fin: V*dC_A/dt + C_A*Fin = Fin*CAin - k*C_A*V
    # Rearrange for dC_A/dt:
    dCA_dt = (Fin * CAin - C_A * Fin - k * C_A * V) / V
    # This can also be written as: dCA_dt = Fin * (CAin - C_A) / V - k * C_A

    # 3. Species B mole balance: d(C_B*V)/dt
    # d(C_B*V)/dt = Fin*CBin + (rate of B produced by reaction)
    # d(C_B*V)/dt = Fin*CBin + k*C_A*V
    # Using product rule: V*dC_B/dt + C_B*dV/dt = Fin*CBin + k*C_A*V
    # Substitute dV/dt = Fin: V*dC_B/dt + C_B*Fin = Fin*CBin + k*C_A*V
    # Rearrange for dC_B/dt:
    dCB_dt = (Fin * CBin - C_B * Fin + k * C_A * V) / V
    # This can also be written as: dCB_dt = Fin * (CBin - C_B) / V + k * C_A

    return [dCA_dt, dCB_dt, dV_dt]
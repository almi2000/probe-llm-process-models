def rhs(t, y, params):
    """
    Calculates the time derivatives for a semi-batch stirred reactor.

    Assumptions:
    1.  Perfectly mixed reactor: Concentrations are uniform throughout the reactor.
    2.  Isothermal conditions: The reaction rate constant 'k' is constant.
    3.  Constant liquid density: Volumetric flow rates are additive, and volume changes
        are directly proportional to mass changes.
    4.  Irreversible first-order reaction: A -> B, with rate r_A = -k * C_A.
    5.  No outflow from the reactor: The liquid volume only increases due to the feed.

    Parameters
    ----------
    t : float
        Current time (s).
    y : array_like
        Current state vector [C_A, C_B, V].
        C_A : Concentration of species A (mol/m^3)
        C_B : Concentration of species B (mol/m^3)
        V   : Liquid volume in the reactor (m^3)
    params : dict
        Dictionary of parameters with the following keys:
        Fin   : Volumetric feed flow rate (m^3/s)
        k     : Reaction rate constant (1/s)
        CAin  : Inlet concentration of species A (mol/m^3)
        CBin  : Inlet concentration of species B (mol/m^3)

    Returns
    -------
    list
        Time derivatives [dC_A/dt, dC_B/dt, dV/dt].
    """
    # Unpack state variables
    C_A, C_B, V = y

    # Unpack parameters
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # Calculate reaction rates
    # r_A is the rate of disappearance of A
    r_A = -k * C_A
    # r_B is the rate of formation of B (stoichiometry A -> B)
    r_B = k * C_A

    # Calculate derivatives

    # 1. Volume balance: dV/dt
    # Since there is no outflow, the rate of change of volume is simply the inflow rate.
    dVdt = Fin

    # 2. Species A mole balance: dC_A/dt
    # General mole balance: d(V*C_A)/dt = Fin*CAin + r_A*V
    # Using product rule: V*dC_A/dt + C_A*dV/dt = Fin*CAin + r_A*V
    # Rearranging for dC_A/dt: dC_A/dt = (Fin*CAin + r_A*V - C_A*dV/dt) / V
    # Substitute dV/dt = Fin:
    dCAdt = (Fin * CAin + r_A * V - C_A * Fin) / V
    # This can be simplified to: dCAdt = Fin * (CAin - C_A) / V + r_A

    # 3. Species B mole balance: dC_B/dt
    # General mole balance: d(V*C_B)/dt = Fin*CBin + r_B*V
    # Using product rule: V*dC_B/dt + C_B*dV/dt = Fin*CBin + r_B*V
    # Rearranging for dC_B/dt: dC_B/dt = (Fin*CBin + r_B*V - C_B*dV/dt) / V
    # Substitute dV/dt = Fin:
    dCBdt = (Fin * CBin + r_B * V - C_B * Fin) / V
    # This can be simplified to: dCBdt = Fin * (CBin - C_B) / V + r_B

    return [dCAdt, dCBdt, dVdt]
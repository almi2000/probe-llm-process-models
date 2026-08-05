def rhs(t, y, params):
    """
    Calculates the time derivatives for a semi-batch stirred reactor.

    Assumptions:
    1. Perfect mixing: Concentrations are uniform throughout the reactor.
    2. Isothermal operation: The reaction rate constant 'k' is constant.
    3. Constant liquid density: Volumetric flow rates are additive, and the
       total volume 'V' is the sum of initial volume and accumulated feed volume.
    4. Irreversible first-order reaction: A -> B, with rate = k * C_A.
    5. No outflow: The liquid volume in the reactor continuously increases.
    6. Stoichiometry: 1 mole of A produces 1 mole of B.

    Parameters
    ----------
    t : float
        Current time (s).
    y : array_like
        Current state vector [C_A, C_B, V].
        C_A : Concentration of species A (mol/m^3).
        C_B : Concentration of species B (mol/m^3).
        V   : Liquid volume in the reactor (m^3).
    params : dict
        Dictionary of parameters:
        Fin   : Volumetric feed rate (m^3/s).
        k     : Reaction rate constant for A -> B (1/s).
        CAin  : Inlet concentration of species A (mol/m^3).
        CBin  : Inlet concentration of species B (mol/m^3).

    Returns
    -------
    dydt : list
        List of time derivatives [dC_A/dt, dC_B/dt, dV/dt].
    """
    # Unpack state variables
    C_A, C_B, V = y

    # Unpack parameters
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # Calculate reaction rate for A (consumption)
    # r_A = -k * C_A
    # Calculate reaction rate for B (production)
    # r_B = +k * C_A

    # Differential equation for volume
    dVdt = Fin

    # Differential equation for C_A
    # d(V*C_A)/dt = Fin * CAin + r_A * V
    # V * dC_A/dt + C_A * dV/dt = Fin * CAin - k * C_A * V
    # V * dC_A/dt + C_A * Fin = Fin * CAin - k * C_A * V
    # dC_A/dt = (Fin * CAin - C_A * Fin - k * C_A * V) / V
    dCAdt = (Fin * (CAin - C_A) - k * C_A * V) / V

    # Differential equation for C_B
    # d(V*C_B)/dt = Fin * CBin + r_B * V
    # V * dC_B/dt + C_B * dV/dt = Fin * CBin + k * C_A * V
    # V * dC_B/dt + C_B * Fin = Fin * CBin + k * C_A * V
    # dC_B/dt = (Fin * CBin - C_B * Fin + k * C_A * V) / V
    dCBdt = (Fin * (CBin - C_B) + k * C_A * V) / V

    return [dCAdt, dCBdt, dVdt]
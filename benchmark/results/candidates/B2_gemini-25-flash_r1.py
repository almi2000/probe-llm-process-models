def rhs(t, y, params):
    """
    Calculates the time derivatives for a semi-batch stirred reactor.

    Assumptions:
    1.  Perfectly mixed: Concentrations are uniform throughout the reactor.
    2.  Isothermal: Temperature is constant, so the rate constant 'k' is constant.
    3.  Constant liquid density: Volumetric flow rates can be used directly;
        reaction does not cause significant volume changes.
    4.  Irreversible reaction: A -> B, no reverse reaction.
    5.  First-order reaction in A: Rate depends only on C_A.
    6.  No outflow: Liquid volume continuously increases.
    7.  Constant feed flow rate (Fin) and inlet concentrations (CAin, CBin).

    Parameters:
        t (float): Current time (s).
        y (list): State vector [C_A, C_B, V]
                  C_A (mol/m^3): Concentration of species A
                  C_B (mol/m^3): Concentration of species B
                  V (m^3): Liquid volume in the reactor
        params (dict): Dictionary of parameters
                       'Fin' (m^3/s): Volumetric feed flow rate
                       'k' (1/s): Reaction rate constant for A -> B
                       'CAin' (mol/m^3): Inlet concentration of A
                       'CBin' (mol/m^3): Inlet concentration of B

    Returns:
        list: Time derivatives [dC_A/dt, dC_B/dt, dV/dt]
    """
    # Unpack state variables
    C_A, C_B, V = y

    # Unpack parameters
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # Calculate derivatives
    # Volume balance: dV/dt = Fin (no outflow)
    dVdt = Fin

    # Species A balance: d(V*C_A)/dt = Fin*CAin - V*k*C_A
    # Using product rule: V*dC_A/dt + C_A*dV/dt = Fin*CAin - V*k*C_A
    # Substitute dV/dt = Fin: V*dC_A/dt + C_A*Fin = Fin*CAin - V*k*C_A
    # Rearrange: dC_A/dt = (Fin*CAin - C_A*Fin - V*k*C_A) / V
    # dC_A/dt = (Fin/V) * (CAin - C_A) - k*C_A
    dCAdt = (Fin / V) * (CAin - C_A) - k * C_A

    # Species B balance: d(V*C_B)/dt = Fin*CBin + V*k*C_A (stoichiometry 1:1 for A->B)
    # Using product rule: V*dC_B/dt + C_B*dV/dt = Fin*CBin + V*k*C_A
    # Substitute dV/dt = Fin: V*dC_B/dt + C_B*Fin = Fin*CBin + V*k*C_A
    # Rearrange: dC_B/dt = (Fin*CBin - C_B*Fin + V*k*C_A) / V
    # dC_B/dt = (Fin/V) * (CBin - C_B) + k*C_A
    dCBdt = (Fin / V) * (CBin - C_B) + k * C_A

    return [dCAdt, dCBdt, dVdt]
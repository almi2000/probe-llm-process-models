def rhs(t, y, params):
    """
    Calculates the time derivatives for a semi-batch stirred reactor.

    Assumptions:
    1. Perfect mixing (concentrations are uniform throughout the reactor).
    2. Isothermal conditions (rate constant k is constant).
    3. Constant liquid density (volumetric flow rates are additive, and volume is a direct measure for mass balances).
    4. Irreversible first-order reaction A -> B.
    5. No outflow from the reactor.

    Args:
        t (float): Current time (s).
        y (list): State vector [C_A, C_B, V]
                  C_A (mol/m^3): Concentration of species A.
                  C_B (mol/m^3): Concentration of species B.
                  V (m^3): Liquid volume in the reactor.
        params (dict): Dictionary of parameters with keys:
                       'Fin' (m^3/s): Volumetric feed flow rate.
                       'k' (1/s): Reaction rate constant for A -> B.
                       'CAin' (mol/m^3): Inlet concentration of species A.
                       'CBin' (mol/m^3): Inlet concentration of species B.

    Returns:
        list: Time derivatives [dC_A/dt, dC_B/dt, dV/dt].
    """
    # Unpack state variables
    C_A, C_B, V = y

    # Unpack parameters
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # Calculate the time derivative of the volume
    # dV/dt = Fin (since there is no outflow)
    dVdt = Fin

    # Calculate the time derivative of species A concentration
    # General balance for a species i in a perfectly mixed variable volume reactor with no outflow:
    # d(V*C_i)/dt = Fin*C_i_in + R_i*V
    # V*dC_i/dt + C_i*dV/dt = Fin*C_i_in + R_i*V
    # V*dC_i/dt + C_i*Fin = Fin*C_i_in + R_i*V
    # V*dC_i/dt = Fin*(C_i_in - C_i) + R_i*V
    # dC_i/dt = (Fin/V)*(C_i_in - C_i) + R_i
    # For species A, R_A = -k*C_A
    dCAdt = (Fin * (CAin - C_A) - k * C_A * V) / V

    # Calculate the time derivative of species B concentration
    # For species B, R_B = +k*C_A
    dCBdt = (Fin * (CBin - C_B) + k * C_A * V) / V

    return [dCAdt, dCBdt, dVdt]
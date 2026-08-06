def rhs(t, y, params):
    """
    Calculates the right-hand side of the species mole balance equations for an
    isothermal, perfectly mixed continuous stirred-tank reactor (CSTR).

    Assumptions:
    1.  Constant liquid volume V.
    2.  Constant liquid density (implies V is constant).
    3.  Perfectly mixed (outlet concentrations are equal to reactor concentrations).
    4.  Isothermal conditions (rate constants k are constant).
    5.  Mass-action kinetics as given.
    6.  All reactions are irreversible.

    Args:
        t (float): Current time (s).
        y (list or np.array): Current state vector of species concentrations [C_A, C_B, C_C, C_D, C_E] (mol/m^3).
        params (dict): Dictionary of parameters with the following keys:
            - F (float): Volumetric flow rate (m^3/s).
            - V (float): Reactor liquid volume (m^3).
            - k1 (float): Rate constant for R1 (m^3/(mol*s)).
            - k2 (float): Rate constant for R2 (1/s).
            - k3 (float): Rate constant for R3 (1/s).
            - k4 (float): Rate constant for R4 (1/s).
            - CAin (float): Inlet concentration of A (mol/m^3).
            - CBin (float): Inlet concentration of B (mol/m^3).
            - CCin (float): Inlet concentration of C (mol/m^3).
            - CDin (float): Inlet concentration of D (mol/m^3).
            - CEin (float): Inlet concentration of E (mol/m^3).

    Returns:
        list: A list of the derivatives [dC_A/dt, dC_B/dt, dC_C/dt, dC_D/dt, dC_E/dt] (mol/(m^3*s)).
    """

    # Unpack state variables
    C_A, C_B, C_C, C_D, C_E = y

    # Unpack parameters
    F = params['F']
    V = params['V']
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    k4 = params['k4']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    CEin = params['CEin']

    # Calculate reaction rates
    r1 = k1 * C_B**2  # R1: 2 B -> C + 2 E
    r2 = k2 * C_A     # R2: A -> E
    r3 = k3 * C_B     # R3: B -> C + D
    r4 = k4 * C_B     # R4: B -> A + D

    # Calculate the net generation term for each species
    # General balance: dCi/dt = (F/V)*(C_iin - Ci) + sum(nu_ij * rj)
    # where nu_ij is the stoichiometric coefficient (negative for reactants, positive for products)

    # Species A balance
    dC_A_dt = (F/V) * (CAin - C_A) - r2 + r4

    # Species B balance
    dC_B_dt = (F/V) * (CBin - C_B) - 2*r1 - r3 - r4

    # Species C balance
    dC_C_dt = (F/V) * (CCin - C_C) + r1 + r3

    # Species D balance
    dC_D_dt = (F/V) * (CDin - C_D) + r3 + r4

    # Species E balance
    dC_E_dt = (F/V) * (CEin - C_E) + 2*r1 + r2

    return [dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt, dC_E_dt]
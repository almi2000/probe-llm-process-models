def rhs(t, y, params):
    """
    Calculates the right-hand side of the ordinary differential equations for an
    isothermal, perfectly mixed continuous stirred-tank reactor (CSTR).

    Assumptions:
    1.  Isothermal operation: Reaction rate constants (k1, k2, k3, k4) are constant.
    2.  Perfectly mixed: Outlet concentrations are identical to reactor concentrations.
    3.  Constant liquid volume (V) and constant density: This implies that the
        volumetric inflow rate (F) equals the volumetric outflow rate.
    4.  Mass-action kinetics: Rate laws are given as specified in the problem.
    5.  Irreversible reactions: No reverse reaction terms are included.

    Args:
        t (float): Current time (s).
        y (list or numpy.array): State vector of species concentrations [C_A, C_B, C_C, C_D, C_E] (mol/m^3).
        params (dict): Dictionary of parameters with the following keys:
            - 'F' (float): Volumetric flow rate (m^3/s).
            - 'V' (float): Reactor liquid volume (m^3).
            - 'k1' (float): Rate constant for R1 (m^3/(mol*s)).
            - 'k2' (float): Rate constant for R2 (1/s).
            - 'k3' (float): Rate constant for R3 (1/s).
            - 'k4' (float): Rate constant for R4 (1/s).
            - 'CAin' (float): Inlet concentration of A (mol/m^3).
            - 'CBin' (float): Inlet concentration of B (mol/m^3).
            - 'CCin' (float): Inlet concentration of C (mol/m^3).
            - 'CDin' (float): Inlet concentration of D (mol/m^3).
            - 'CEin' (float): Inlet concentration of E (mol/m^3).

    Returns:
        list: A list of the derivatives [dCA/dt, dCB/dt, dCC/dt, dCD/dt, dCE/dt] (mol/(m^3*s)).
    """
    # Unpack state variables (concentrations in mol/m^3)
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

    # Calculate reaction rates (mol/(m^3*s))
    # R1: 2 B -> C + 2 E     with r1 = k1 * C_B**2
    # R2: A   -> E           with r2 = k2 * C_A
    # R3: B   -> C + D       with r3 = k3 * C_B
    # R4: B   -> A + D       with r4 = k4 * C_B
    r1 = k1 * C_B**2
    r2 = k2 * C_A
    r3 = k3 * C_B
    r4 = k4 * C_B

    # Calculate the net generation term (R_i) for each species
    # The general mole balance is: dC_i/dt = (F/V) * (C_i_in - C_i) + R_i
    # R_i is the sum of (stoichiometric_coefficient * reaction_rate) for all reactions involving species i.
    # Stoichiometric coefficients are positive for products and negative for reactants.

    # Species A: Consumed by R2, Produced by R4
    R_A = -r2 + r4

    # Species B: Consumed by R1 (coeff 2), R3, R4
    R_B = -2 * r1 - r3 - r4

    # Species C: Produced by R1, R3
    R_C = r1 + r3

    # Species D: Produced by R3, R4
    R_D = r3 + r4

    # Species E: Produced by R1 (coeff 2), R2
    R_E = 2 * r1 + r2

    # Calculate the derivatives dC_i/dt
    dCA_dt = (F / V) * (CAin - C_A) + R_A
    dCB_dt = (F / V) * (CBin - C_B) + R_B
    dCC_dt = (F / V) * (CCin - C_C) + R_C
    dCD_dt = (F / V) * (CDin - C_D) + R_D
    dCE_dt = (F / V) * (CEin - C_E) + R_E

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]
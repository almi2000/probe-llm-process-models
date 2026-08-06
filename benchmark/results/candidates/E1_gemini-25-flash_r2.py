def rhs(t, y, params):
    """
    Calculates the right-hand side of the species mole balance equations for an
    isothermal, perfectly mixed continuous stirred-tank reactor (CSTR).

    Assumptions:
    1.  Constant liquid density.
    2.  Perfect mixing, so outlet concentrations are equal to reactor concentrations.
    3.  Isothermal operation, so rate constants (k1-k4) are constant.
    4.  Constant reactor volume V.
    5.  Mass-action kinetics as given for irreversible reactions.

    Parameters:
    t : float
        Current time (s). (Not used in this steady-state formulation, but required by solve_ivp).
    y : list or numpy array
        A list or array of current species concentrations [C_A, C_B, C_C, C_D, C_E] (mol/m^3).
    params : dict
        A dictionary containing reactor parameters:
        - F: Volumetric flow rate (m^3/s)
        - V: Liquid volume of the CSTR (m^3)
        - k1, k2, k3, k4: Reaction rate constants (units depend on reaction order)
          - k1: (m^3/mol)/s for r1 = k1 * C_B**2
          - k2: 1/s for r2 = k2 * C_A
          - k3: 1/s for r3 = k3 * C_B
          - k4: 1/s for r4 = k4 * C_B
        - CAin, CBin, CCin, CDin, CEin: Inlet concentrations (mol/m^3)

    Returns:
    dydt : list
        A list of the derivatives [dC_A/dt, dC_B/dt, dC_C/dt, dC_D/dt, dC_E/dt] (mol/(m^3*s)).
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

    # Calculate net generation terms for each species (sum of nu_ij * r_j)
    # Note: nu_ij is positive for products, negative for reactants.
    # d(C_i)/dt = (F/V) * (C_i_in - C_i) + (sum of nu_ij * r_j)

    # Species A balance
    # Consumption: -r2 (from R2)
    # Generation: +r4 (from R4)
    dC_A_dt = (F/V) * (CAin - C_A) - r2 + r4

    # Species B balance
    # Consumption: -2*r1 (from R1), -r3 (from R3), -r4 (from R4)
    dC_B_dt = (F/V) * (CBin - C_B) - 2*r1 - r3 - r4

    # Species C balance
    # Generation: +r1 (from R1), +r3 (from R3)
    dC_C_dt = (F/V) * (CCin - C_C) + r1 + r3

    # Species D balance
    # Generation: +r3 (from R3), +r4 (from R4)
    dC_D_dt = (F/V) * (CDin - C_D) + r3 + r4

    # Species E balance
    # Generation: +2*r1 (from R1), +r2 (from R2)
    dC_E_dt = (F/V) * (CEin - C_E) + 2*r1 + r2

    return [dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt, dC_E_dt]
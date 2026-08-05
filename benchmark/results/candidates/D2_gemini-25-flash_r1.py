def rhs(t, y, params):
    """
    Calculates the right-hand side of the ordinary differential equations for an
    isothermal, perfectly mixed CSTR with the Van de Vusse reaction scheme.

    Assumptions:
    1.  Isothermal operation: Reaction rate constants (k1, k2, k3) are constant.
    2.  Perfectly mixed CSTR: Concentrations within the reactor are uniform and
        equal to the outlet concentrations.
    3.  Constant liquid volume (V): The reactor volume does not change over time.
    4.  Constant liquid density: Volumetric flow rates are additive and constant.
    5.  Irreversible reactions: Only forward reactions are considered as given.
    6.  Elementary reactions: The given rate laws directly correspond to the
        stoichiometry and reaction orders.

    Parameters:
    t : float
        Current time (s). (Not used in this time-invariant system, but required by solve_ivp).
    y : list or numpy array
        State vector [C_A, C_B, C_C, C_D] in mol/m^3.
    params : dict
        Dictionary of parameters with keys:
        'F' (volumetric flow rate, m^3/s)
        'V' (reactor liquid volume, m^3)
        'k1' (rate constant for A->B, 1/s)
        'k2' (rate constant for B->C, 1/s)
        'k3' (rate constant for 2A->D, m^3/(mol*s))
        'CAin' (inlet concentration of A, mol/m^3)
        'CBin' (inlet concentration of B, mol/m^3)
        'CCin' (inlet concentration of C, mol/m^3)
        'CDin' (inlet concentration of D, mol/m^3)

    Returns:
    list
        List of derivatives [dC_A/dt, dC_B/dt, dC_C/dt, dC_D/dt] in mol/(m^3*s).
    """
    # Unpack state variables
    C_A, C_B, C_C, C_D = y

    # Unpack parameters
    F = params['F']
    V = params['V']
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']

    # Calculate dilution rate (1/tau)
    dilution_rate = F / V

    # Calculate reaction rates based on current concentrations
    # r1: A -> B, rate = k1 * C_A
    # r2: B -> C, rate = k2 * C_B
    # r3: 2A -> D, rate = k3 * C_A**2
    r1 = k1 * C_A
    r2 = k2 * C_B
    r3 = k3 * C_A**2

    # Calculate net rates of formation for each species (mol/m^3/s)
    # R_A = -r1 - 2*r3 (2 moles of A consumed per mole of D formed)
    # R_B = +r1 - r2
    # R_C = +r2
    # R_D = +r3
    R_A = -r1 - 2 * r3
    R_B = r1 - r2
    R_C = r2
    R_D = r3

    # Mass balance for each species: dCi/dt = (F/V)*(Ci_in - Ci) + Ri
    dC_A_dt = dilution_rate * (CAin - C_A) + R_A
    dC_B_dt = dilution_rate * (CBin - C_B) + R_B
    dC_C_dt = dilution_rate * (CCin - C_C) + R_C
    dC_D_dt = dilution_rate * (CDin - C_D) + R_D

    return [dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt]
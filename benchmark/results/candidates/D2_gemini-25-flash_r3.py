def rhs(t, y, params):
    """
    Calculates the right-hand side of the differential equations for an
    isothermal, perfectly mixed CSTR with the Van de Vusse reaction scheme.

    Assumptions:
    1.  Isothermal operation: Reaction rate constants (k1, k2, k3) are constant.
    2.  Perfectly mixed CSTR: Concentrations are uniform throughout the reactor
        and equal to the outlet concentrations.
    3.  Constant liquid volume V: The reactor volume V does not change with time.
    4.  Constant liquid density: Volumetric flow rate F is constant.
    5.  Irreversible reactions: The given rate expressions represent forward reactions only.
    6.  Reaction orders as specified:
        - r1 = k1*C_A (first order in A)
        - r2 = k2*C_B (first order in B)
        - r3 = k3*C_A**2 (second order in A)
    7.  Stoichiometry as given: A -> B, B -> C, 2A -> D.

    Parameters
    ----------
    t : float
        Current time (s). Not used in this function as the system is
        time-invariant, but required by solve_ivp signature.
    y : list or array_like
        Current state vector of concentrations [C_A, C_B, C_C, C_D] (mol/m^3).
    params : dict
        Dictionary of parameters with the following keys:
        - F (float): Volumetric flow rate (m^3/s)
        - V (float): Liquid volume in the CSTR (m^3)
        - k1 (float): Rate constant for A -> B (1/s)
        - k2 (float): Rate constant for B -> C (1/s)
        - k3 (float): Rate constant for 2A -> D (m^3/(mol*s))
        - CAin (float): Inlet concentration of A (mol/m^3)
        - CBin (float): Inlet concentration of B (mol/m^3)
        - CCin (float): Inlet concentration of C (mol/m^3)
        - CDin (float): Inlet concentration of D (mol/m^3)

    Returns
    -------
    list
        A list of the time derivatives [dCA/dt, dCB/dt, dCC/dt, dCD/dt] (mol/(m^3*s)).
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

    # Calculate reaction rates
    r1 = k1 * C_A
    r2 = k2 * C_B
    r3 = k3 * C_A**2

    # Calculate net rates of formation for each species (mol/(m^3*s))
    # R_A = -r1 - 2*r3
    # R_B = r1 - r2
    # R_C = r2
    # R_D = r3

    # Mass balance for each species (dCi/dt = (F/V)*(Ci_in - Ci) + Ri)
    dCA_dt = (F/V) * (CAin - C_A) - r1 - 2 * r3
    dCB_dt = (F/V) * (CBin - C_B) + r1 - r2
    dCC_dt = (F/V) * (CCin - C_C) + r2
    dCD_dt = (F/V) * (CDin - C_D) + r3

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]
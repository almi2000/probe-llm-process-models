def rhs(t, y, params):
    """
    Calculates the right-hand side of the ordinary differential equations for an
    isothermal, perfectly mixed continuous stirred-tank reactor (CSTR) with
    the Van de Vusse reaction scheme.

    Assumptions:
    1. Isothermal conditions: Reaction rate constants k1, k2, k3 are constant.
    2. Perfectly mixed CSTR: Concentrations are uniform throughout the reactor
       and equal to the outlet concentrations.
    3. Constant liquid volume V: The reactor volume does not change with time.
    4. Constant liquid density: Volumetric flow rates are constant.
    5. Irreversible reactions: No reverse reactions are considered.
    6. Reaction orders are as given: r1 and r2 are first-order, r3 is
       second-order with respect to A.

    Parameters
    ----------
    t : float
        Current time (s). (Not explicitly used in this time-invariant system,
        but required by solve_ivp signature).
    y : list or numpy.ndarray
        A list or array of the current state variables [C_A, C_B, C_C, C_D]
        in mol/m^3.
    params : dict
        A dictionary containing the reactor parameters:
        - 'F': Volumetric flow rate (m^3/s)
        - 'V': Liquid volume in the CSTR (m^3)
        - 'k1': Rate constant for A -> B (1/s)
        - 'k2': Rate constant for B -> C (1/s)
        - 'k3': Rate constant for 2A -> D (m^3/(mol*s))
        - 'CAin': Inlet concentration of A (mol/m^3)
        - 'CBin': Inlet concentration of B (mol/m^3)
        - 'CCin': Inlet concentration of C (mol/m^3)
        - 'CDin': Inlet concentration of D (mol/m^3)

    Returns
    -------
    list
        A list of the derivatives [dCA/dt, dCB/dt, dCC/dt, dCD/dt] in mol/(m^3*s).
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
    r1 = k1 * C_A        # A -> B
    r2 = k2 * C_B        # B -> C
    r3 = k3 * C_A**2     # 2A -> D

    # Calculate net rates of formation for each species (mol/(m^3*s))
    # R_A = -r1 - 2*r3
    # R_B = +r1 - r2
    # R_C = +r2
    # R_D = +r3

    # Mass balance equations for each species (dCi/dt = (F/V)*(Ci_in - Ci) + Ri)
    dCA_dt = (F/V) * (CAin - C_A) - r1 - 2 * r3
    dCB_dt = (F/V) * (CBin - C_B) + r1 - r2
    dCC_dt = (F/V) * (CCin - C_C) + r2
    dCD_dt = (F/V) * (CDin - C_D) + r3

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]
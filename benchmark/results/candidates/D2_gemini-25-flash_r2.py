def rhs(t, y, params):
    """
    Calculates the right-hand side of the differential equations for an isothermal,
    perfectly mixed continuous stirred-tank reactor (CSTR) undergoing the Van de Vusse scheme.

    Assumptions:
    1.  Isothermal operation: Reaction rate constants (k1, k2, k3) are constant.
    2.  Perfectly mixed CSTR: Concentrations are uniform throughout the reactor and equal to outlet concentrations.
    3.  Constant liquid volume V: The volume of liquid in the reactor does not change with time.
    4.  Constant liquid density: Volumetric flow rate F is constant.
    5.  Irreversible reactions: No reverse reactions are considered.
    6.  Rate laws are elementary as given by the problem statement.

    Parameters
    ----------
    t : float
        Current time (s). (Not used in this specific ODE system as it's autonomous, but required by solve_ivp signature).
    y : list or numpy.ndarray
        A list or array of the current state variables:
        y[0] = C_A (mol/m^3) - Concentration of species A
        y[1] = C_B (mol/m^3) - Concentration of species B
        y[2] = C_C (mol/m^3) - Concentration of species C
        y[3] = C_D (mol/m^3) - Concentration of species D
    params : dict
        A dictionary containing the system parameters:
        'F' : Volumetric flow rate (m^3/s)
        'V' : Liquid volume in the CSTR (m^3)
        'k1' : Rate constant for A -> B (1/s)
        'k2' : Rate constant for B -> C (1/s)
        'k3' : Rate constant for 2A -> D (m^3/(mol*s))
        'CAin' : Inlet concentration of A (mol/m^3)
        'CBin' : Inlet concentration of B (mol/m^3)
        'CCin' : Inlet concentration of C (mol/m^3)
        'CDin' : Inlet concentration of D (mol/m^3)

    Returns
    -------
    dydt : list
        A list of the derivatives [dCA/dt, dCB/dt, dCC/dt, dCD/dt] (mol/(m^3*s)).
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
    r1 = k1 * C_A       # Rate of A -> B
    r2 = k2 * C_B       # Rate of B -> C
    r3 = k3 * C_A**2    # Rate of 2A -> D

    # Calculate the derivatives for each species based on mass balance:
    # V * dCi/dt = F * (Ci_in - Ci) + V * Ri
    # dCi/dt = (F/V) * (Ci_in - Ci) + Ri

    # Species A balance: consumed by r1, consumed by r3 (2 moles per reaction)
    dCA_dt = (F/V) * (CAin - C_A) - r1 - 2 * r3

    # Species B balance: produced by r1, consumed by r2
    dCB_dt = (F/V) * (CBin - C_B) + r1 - r2

    # Species C balance: produced by r2
    dCC_dt = (F/V) * (CCin - C_C) + r2

    # Species D balance: produced by r3
    dCD_dt = (F/V) * (CDin - C_D) + r3

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]
def rhs(t, y, params):
    """
    Calculates the time derivatives of species concentrations in an isothermal,
    perfectly mixed continuous stirred-tank reactor (CSTR).

    Assumptions (all based on the problem statement):
    1.  Isothermal conditions: Reaction rate constants (k1, k2, k3) are constant.
    2.  Perfectly mixed: Outlet concentrations are equal to the reactor concentrations.
    3.  Constant liquid volume V: This implies the inlet volumetric flow rate F_in
        equals the outlet volumetric flow rate F_out, both equal to F.
    4.  Constant liquid density.
    5.  Irreversible reactions: No reverse reactions are considered.

    Parameters
    ----------
    t : float
        Current time (s). Not explicitly used in the ODEs for this system,
        but required by scipy.integrate.solve_ivp.
    y : list or array
        A list or array of the current concentrations [C_A, C_B, C_C, C_D] (mol/m^3).
        - y[0] = C_A (concentration of species A)
        - y[1] = C_B (concentration of species B)
        - y[2] = C_C (concentration of species C)
        - y[3] = C_D (concentration of species D)
    params : dict
        A dictionary containing the system parameters:
        - 'F': Volumetric flow rate (m^3/s)
        - 'V': Reactor liquid volume (m^3)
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
    r1 = k1 * C_A       # Rate of A -> B
    r2 = k2 * C_B       # Rate of B -> C
    r3 = k3 * C_A**2    # Rate of 2A -> D

    # Calculate time derivatives for each species based on mass balance:
    # V * dCi/dt = F * (Ci_in - Ci) + V * sum(stoichiometric_coeff_i_j * r_j)

    # Species A balance:
    # Inlet/Outlet: F * (CAin - C_A)
    # Consumption by reaction 1: -V * r1
    # Consumption by reaction 3: -2 * V * r3 (2 moles of A consumed per mole of D formed)
    dCA_dt = (F/V) * (CAin - C_A) - r1 - 2 * r3

    # Species B balance:
    # Inlet/Outlet: F * (CBin - C_B)
    # Production by reaction 1: +V * r1
    # Consumption by reaction 2: -V * r2
    dCB_dt = (F/V) * (CBin - C_B) + r1 - r2

    # Species C balance:
    # Inlet/Outlet: F * (CCin - C_C)
    # Production by reaction 2: +V * r2
    dCC_dt = (F/V) * (CCin - C_C) + r2

    # Species D balance:
    # Inlet/Outlet: F * (CDin - C_D)
    # Production by reaction 3: +V * r3
    dCD_dt = (F/V) * (CDin - C_D) + r3

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]
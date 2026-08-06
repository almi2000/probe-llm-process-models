def rhs(t, y, params):
    """
    Calculates the right-hand side of the ODEs for an isothermal, perfectly mixed CSTR
    with the Van de Vusse reaction scheme.

    Assumptions:
    1.  Isothermal conditions: Reaction rate constants k1, k2, k3 are constant.
    2.  Perfectly mixed: Concentrations within the reactor are uniform and equal to outlet concentrations.
    3.  Constant liquid volume V: The total volume of liquid in the reactor does not change.
    4.  Constant liquid density: Volumetric flow rates are conserved (F_in = F_out = F).
    5.  Irreversible reactions: Reactions proceed only in the forward direction.

    Args:
        t (float): Current time (s).
        y (list or np.array): State vector [C_A, C_B, C_C, C_D] (mol/m^3).
        params (dict): Dictionary of parameters with the following keys:
            - F (float): Volumetric flow rate (m^3/s)
            - V (float): Reactor liquid volume (m^3)
            - k1 (float): Rate constant for A -> B (1/s)
            - k2 (float): Rate constant for B -> C (1/s)
            - k3 (float): Rate constant for 2A -> D (m^3/(mol*s))
            - CAin (float): Inlet concentration of A (mol/m^3)
            - CBin (float): Inlet concentration of B (mol/m^3)
            - CCin (float): Inlet concentration of C (mol/m^3)
            - CDin (float): Inlet concentration of D (mol/m^3)

    Returns:
        list: Derivatives [dCA/dt, dCB/dt, dCC/dt, dCD/dt] (mol/(m^3*s)).
    """
    # Unpack state variables
    CA, CB, CC, CD = y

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
    r1 = k1 * CA  # A -> B
    r2 = k2 * CB  # B -> C
    r3 = k3 * CA**2 # 2A -> D

    # Calculate derivatives for each species using mole balance: dCi/dt = (F/V)*(Ci_in - Ci) + sum(nu_ij * r_j)
    dCA_dt = (F/V) * (CAin - CA) - r1 - 2 * r3
    dCB_dt = (F/V) * (CBin - CB) + r1 - r2
    dCC_dt = (F/V) * (CCin - CC) + r2
    dCD_dt = (F/V) * (CDin - CD) + r3

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]
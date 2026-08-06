def rhs(t, y, params):
    """
    Calculates the right-hand side of the ordinary differential equations (ODEs)
    for an isothermal, perfectly mixed CSTR with a constant liquid volume.

    Assumptions:
    1. Isothermal conditions: Reaction rate constants (k1, k2, k3, k4) are constant.
    2. Perfectly mixed CSTR: Concentrations are uniform throughout the reactor and
       equal to the outlet concentrations.
    3. Constant liquid volume V: Implies volumetric flow rate in equals volumetric
       flow rate out (F_in = F_out = F).
    4. Constant liquid density: Supports the constant volumetric flow rate assumption.
    5. Mass-action kinetics: Rate laws are as given in the problem description.
    6. Irreversible reactions: Rates are only considered in the forward direction.

    Args:
        t (float): Current time (s).
        y (list or np.array): State vector of species concentrations [C_A, C_B, C_C, C_D, C_E] (mol/m^3).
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
        list: A list of the derivatives [dCA/dt, dCB/dt, dCC/dt, dCD/dt, dCE/dt] (mol/(m^3*s)).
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

    # Calculate mole balances (dCi/dt = (F/V)*(Ci_in - Ci) + sum(nu_ij * rj))
    # Species A
    dCA_dt = (F/V) * (CAin - C_A) - r2 + r4

    # Species B
    dCB_dt = (F/V) * (CBin - C_B) - 2 * r1 - r3 - r4

    # Species C
    dCC_dt = (F/V) * (CCin - C_C) + r1 + r3

    # Species D
    dCD_dt = (F/V) * (CDin - C_D) + r3 + r4

    # Species E
    dCE_dt = (F/V) * (CEin - C_E) + 2 * r1 + r2

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]
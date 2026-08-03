def rhs(t, y, params):
    """
    Calculates the right-hand side of the differential equations for a CSTR.

    Parameters
    ----------
    t : float
        Current time (s).
    y : list or array
        Current state vector [C_A, C_B] (mol/m^3).
        C_A = y[0]
        C_B = y[1]
    params : dict
        Dictionary of parameters with keys:
        F (float): Volumetric flow rate (m^3/s)
        V (float): Reactor volume (m^3)
        k (float): Reaction rate constant (m^3/(mol*s))
        CAin (float): Inlet concentration of A (mol/m^3)
        CBin (float): Inlet concentration of B (mol/m^3)

    Returns
    -------
    list
        List of derivatives [dC_A/dt, dC_B/dt] (mol/(m^3*s)).
    """
    # State variables
    C_A = y[0]
    C_B = y[1]

    # Parameters
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # Assumptions:
    # 1. Constant liquid volume V.
    # 2. Perfectly mixed CSTR (outlet concentrations equal reactor concentrations).
    # 3. Isothermal reactor (rate constant k is constant).
    # 4. Constant liquid density (volumetric flow rates are constant).
    # 5. Irreversible reaction: 2A -> B.
    # 6. Volumetric reaction rate is r = k * C_A**2 (mol of reaction / (m^3 * s)).

    # Volumetric reaction rate (mol of reaction / (m^3 * s))
    # The rate is defined as r = k * C_A**2
    reaction_rate = k * C_A**2

    # Molar rates of consumption/generation for each species (mol / (m^3 * s))
    # From stoichiometry 2A -> B:
    # For every 1 mole of reaction, 2 moles of A are consumed.
    # For every 1 mole of reaction, 1 mole of B is generated.
    rate_A_consumption = -2 * reaction_rate
    rate_B_generation = +1 * reaction_rate

    # Mass balance for species A: V * dC_A/dt = F * C_Ain - F * C_A + V * (rate_A_consumption)
    dCAdt = (F/V) * (CAin - C_A) + rate_A_consumption

    # Mass balance for species B: V * dC_B/dt = F * C_Bin - F * C_B + V * (rate_B_generation)
    dCBdt = (F/V) * (CBin - C_B) + rate_B_generation

    return [dCAdt, dCBdt]
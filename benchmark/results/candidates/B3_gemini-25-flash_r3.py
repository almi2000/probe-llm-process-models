def rhs(t, y, params):
    """
    Calculates the right-hand side of the ODEs for a CSTR with an irreversible reaction 2A -> B.

    Assumptions:
    1.  Perfect mixing: Concentrations inside the reactor are uniform and equal to outlet concentrations.
    2.  Constant liquid volume V: Inlet and outlet volumetric flow rates are equal (F_in = F_out = F).
    3.  Isothermal operation: The reaction rate constant k is constant.
    4.  Constant liquid density: Volumetric flow rates are additive and mass balance simplifies to molar balance
        with constant volume.
    5.  Irreversible reaction: 2A -> B.

    Parameters:
    t : float
        Current time (s). (Not used for this steady-state model, but required by solve_ivp signature).
    y : list or array
        State vector [C_A, C_B] (mol/m^3).
        C_A = y[0]
        C_B = y[1]
    params : dict
        Dictionary of parameters with keys:
        F : Volumetric flow rate (m^3/s)
        V : Reactor liquid volume (m^3)
        k : Reaction rate constant for r = k*C_A**2 (m^3/(mol*s))
        CAin : Inlet concentration of species A (mol/m^3)
        CBin : Inlet concentration of species B (mol/m^3)

    Returns:
    list
        A list containing [dC_A/dt, dC_B/dt] (mol/(m^3*s)).
    """
    # Unpack state variables
    C_A = y[0]
    C_B = y[1]

    # Unpack parameters
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # Calculate volumetric reaction rate (mol of reaction per m^3 per s)
    r = k * C_A**2

    # Mole balance for species A: V * dC_A/dt = F * CAin - F * C_A - V * (2 * r)
    dC_A_dt = (F / V) * (CAin - C_A) - 2 * r

    # Mole balance for species B: V * dC_B/dt = F * CBin - F * C_B + V * r
    dC_B_dt = (F / V) * (CBin - C_B) + r

    return [dC_A_dt, dC_B_dt]
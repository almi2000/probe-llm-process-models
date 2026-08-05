def rhs(t, y, params):
    """
    Calculates the right-hand side of the ODEs for a continuous stirred-tank reactor (CSTR).

    Assumptions:
    1.  Perfect mixing: Concentrations inside the reactor are uniform and equal to the outlet concentrations.
    2.  Constant liquid volume V: The reactor volume does not change with time.
    3.  Isothermal operation: The temperature is constant, so the rate constant k is constant.
    4.  Constant liquid density: Volumetric flow rates are additive and constant.
    5.  Irreversible reaction: The reverse reaction B -> 2A is neglected.
    6.  Reaction order: The reaction is exactly second order with respect to A, as given.
    7.  Units consistency: All input parameters and state variables are assumed to be in consistent SI units.

    Parameters
    ----------
    t : float
        Current time (s). (Not used in this specific model as it's autonomous, but required by solve_ivp).
    y : list or array_like
        Current state vector, y = [C_A, C_B] (mol/m^3).
    params : dict
        Dictionary of parameters with keys:
        - F: Volumetric flow rate (m^3/s)
        - V: Reactor liquid volume (m^3)
        - k: Reaction rate constant (m^3/(mol*s))
        - CAin: Inlet concentration of species A (mol/m^3)
        - CBin: Inlet concentration of species B (mol/m^3)

    Returns
    -------
    list
        The derivatives [dCA/dt, dCB/dt] (mol/(m^3*s)).
    """
    # Unpack state variables
    CA, CB = y

    # Unpack parameters
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # Calculate volumetric reaction rate (mol of reaction per m^3 per s)
    # r = k * C_A**2
    # Note: The problem statement defines r as 'mol of reaction per m^3 per s'.
    # For 2A -> B, if r is the rate of reaction, then:
    # Rate of consumption of A = -2 * r
    # Rate of production of B = +1 * r
    r_reaction = k * CA**2

    # Mole balance for species A: V * dCA/dt = F * CAin - F * CA + V * R_A
    # R_A = -2 * r_reaction (mol A / m^3 / s)
    dCA_dt = (F / V) * (CAin - CA) - 2 * r_reaction

    # Mole balance for species B: V * dCB/dt = F * CBin - F * CB + V * R_B
    # R_B = +1 * r_reaction (mol B / m^3 / s)
    dCB_dt = (F / V) * (CBin - CB) + r_reaction

    return [dCA_dt, dCB_dt]
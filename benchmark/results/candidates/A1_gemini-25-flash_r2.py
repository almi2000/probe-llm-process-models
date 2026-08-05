def rhs(t, y, params):
    """
    Calculates the time derivatives of concentrations for a CSTR.

    Assumptions:
    1.  Perfect mixing: Reactor concentrations are uniform and equal to outlet concentrations.
    2.  Constant liquid volume V: Simplifies the mass balance equation.
    3.  Constant volumetric flow rate F: Inlet and outlet flow rates are equal.
    4.  Isothermal operation: Reaction rate constant k is constant.
    5.  Constant liquid density: Volumetric flow rates can be used directly in mass balances.
    6.  Irreversible first-order reaction: A -> B, rate = k * C_A.

    Parameters
    ----------
    t : float
        Current time (s).
    y : array_like
        State vector, y = [C_A, C_B] in mol/m^3.
        C_A: Concentration of species A in the reactor.
        C_B: Concentration of species B in the reactor.
    params : dict
        Dictionary of parameters with the following keys and SI units:
        F : Volumetric flow rate (m^3/s)
        V : Reactor volume (m^3)
        k : Reaction rate constant (1/s)
        CAin : Inlet concentration of species A (mol/m^3)
        CBin : Inlet concentration of species B (mol/m^3)

    Returns
    -------
    list
        Time derivatives of the concentrations [dC_A/dt, dC_B/dt] in mol/(m^3*s).
    """
    # Extract state variables
    C_A = y[0]
    C_B = y[1]

    # Extract parameters
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # Calculate reaction rate for species A (consumption)
    # -r_A = k * C_A
    reaction_rate_A = -k * C_A

    # Calculate reaction rate for species B (formation)
    # r_B = k * C_A
    reaction_rate_B = k * C_A

    # Mass balance for species A: dC_A/dt = (F/V) * (CAin - C_A) + r_A
    dCA_dt = (F / V) * (CAin - C_A) + reaction_rate_A

    # Mass balance for species B: dC_B/dt = (F/V) * (CBin - C_B) + r_B
    dCB_dt = (F / V) * (CBin - C_B) + reaction_rate_B

    return [dCA_dt, dCB_dt]
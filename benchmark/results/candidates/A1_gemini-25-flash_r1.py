def rhs(t, y, params):
    """
    Calculates the time derivatives of concentrations in a CSTR for species A and B.

    Assumptions:
    1.  Perfectly mixed reactor: Concentrations inside the reactor are uniform.
    2.  Constant liquid volume V: Inlet and outlet volumetric flow rates are equal.
    3.  Isothermal operation: Reaction rate constant k is constant.
    4.  Constant liquid density: Volumetric flow rates can be used directly in mass balances.
    5.  Irreversible first-order reaction: A -> B, with rate = k * C_A.

    Parameters:
    t : float
        Current time (not explicitly used in this autonomous system).
    y : array_like
        State vector [C_A, C_B] in mol/m^3.
        C_A = y[0] (concentration of species A in the reactor)
        C_B = y[1] (concentration of species B in the reactor)
    params : dict
        Dictionary of parameters:
        F (float): Volumetric flow rate (m^3/s)
        V (float): Reactor volume (m^3)
        k (float): Reaction rate constant (1/s)
        CAin (float): Inlet concentration of A (mol/m^3)
        CBin (float): Inlet concentration of B (mol/m^3)

    Returns:
    list
        List of time derivatives [dC_A/dt, dC_B/dt] in mol/(m^3*s).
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

    # Calculate the dilution rate (inverse of space time)
    dilution_rate = F / V  # units: 1/s

    # Rate of reaction for A (consumption)
    # For A -> B, rate of consumption of A = k * C_A
    r_A = -k * C_A  # units: mol/(m^3*s)

    # Rate of reaction for B (formation)
    # For A -> B (1:1 stoichiometry), rate of formation of B = k * C_A
    r_B = k * C_A  # units: mol/(m^3*s)

    # Mass balance for species A: dC_A/dt = (F/V)*(CAin - C_A) + r_A
    dC_A_dt = dilution_rate * (CAin - C_A) + r_A

    # Mass balance for species B: dC_B/dt = (F/V)*(CBin - C_B) + r_B
    dC_B_dt = dilution_rate * (CBin - C_B) + r_B

    return [dC_A_dt, dC_B_dt]
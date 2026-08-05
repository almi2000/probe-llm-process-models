def rhs(t, y, params):
    """
    Calculates the time derivatives of concentrations for a CSTR.

    Assumptions:
    1.  Perfect mixing: Reactor outlet concentrations are identical to the
        concentrations within the reactor.
    2.  Constant liquid volume: Implies that the volumetric flow rate in
        equals the volumetric flow rate out (F_in = F_out = F).
    3.  Isothermal operation: The reaction rate constant 'k' is constant.
    4.  Constant liquid density: Volumetric flow rates are additive and constant.
    5.  Irreversible first-order reaction: A -> B, with rate -rA = k * CA.
    6.  Stoichiometric coefficient of B formed from A is 1.

    Parameters:
    t : float
        Current time (s). (Not used in this function as the ODEs are autonomous)
    y : list or array
        State vector, y = [C_A, C_B] in mol/m^3.
        C_A = y[0]
        C_B = y[1]
    params : dict
        Dictionary of parameters with the following keys:
        F : Volumetric flow rate (m^3/s)
        V : Reactor volume (m^3)
        k : Reaction rate constant (1/s)
        CAin : Inlet concentration of species A (mol/m^3)
        CBin : Inlet concentration of species B (mol/m^3)

    Returns:
    list
        Time derivatives of the concentrations, [dC_A/dt, dC_B/dt] in mol/(m^3*s).
    """
    C_A = y[0]
    C_B = y[1]

    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # Calculate the reaction rate for species A
    # Rate of consumption of A = -r_A = k * C_A
    # Rate of generation of A = r_A = -k * C_A
    r_A_gen = -k * C_A

    # Calculate the reaction rate for species B
    # Rate of generation of B = r_B = k * C_A (due to 1:1 stoichiometry A -> B)
    r_B_gen = k * C_A

    # Mass balance for species A: V * dC_A/dt = F * CAin - F * C_A + V * r_A_gen
    dC_A_dt = (F / V) * (CAin - C_A) + r_A_gen

    # Mass balance for species B: V * dC_B/dt = F * CBin - F * C_B + V * r_B_gen
    dC_B_dt = (F / V) * (CBin - C_B) + r_B_gen

    return [dC_A_dt, dC_B_dt]
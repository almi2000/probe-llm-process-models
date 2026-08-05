def rhs(t, y, params):
    """
    Right-hand side function for a CSTR with an irreversible second-order reaction 2A -> B.

    Assumptions:
    1.  The reactor is perfectly mixed, so concentrations inside are uniform and
        equal to the outlet concentrations.
    2.  The liquid volume V is constant.
    3.  The liquid density is constant, implying constant volumetric flow rate F
        through the reactor (inlet F = outlet F).
    4.  The reactor is isothermal, so the rate constant k is constant.
    5.  The reaction 2A -> B is irreversible.
    6.  The reaction rate is second order with respect to species A, r = k*C_A**2.
    7.  The rate 'r' is defined as moles of reaction per unit volume per unit time.

    Parameters:
        t (float): Current time (s).
        y (list): State vector [C_A, C_B] (mol/m^3).
            C_A: Concentration of species A.
            C_B: Concentration of species B.
        params (dict): Dictionary of parameters.
            F (float): Volumetric flow rate (m^3/s).
            V (float): Reactor liquid volume (m^3).
            k (float): Reaction rate constant (m^3/(mol*s)).
            CAin (float): Inlet concentration of species A (mol/m^3).
            CBin (float): Inlet concentration of species B (mol/m^3).

    Returns:
        list: Derivatives [dC_A/dt, dC_B/dt] (mol/(m^3*s)).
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

    # Calculate volumetric reaction rate (mol of reaction / m^3 / s)
    # r = k * C_A**2
    # Note: C_A is used as the concentration inside the reactor due to perfect mixing.
    reaction_rate = k * C_A**2

    # Mole balance for species A: dC_A/dt = (F/V)*(CAin - C_A) + R_A
    # Stoichiometry: 2A -> B, so for every 'r' moles of reaction, 2 moles of A are consumed.
    # R_A = -2 * r
    dC_A_dt = (F/V) * (CAin - C_A) - 2 * reaction_rate

    # Mole balance for species B: dC_B/dt = (F/V)*(CBin - C_B) + R_B
    # Stoichiometry: 2A -> B, so for every 'r' moles of reaction, 1 mole of B is produced.
    # R_B = +1 * r
    dC_B_dt = (F/V) * (CBin - C_B) + reaction_rate

    return [dC_A_dt, dC_B_dt]
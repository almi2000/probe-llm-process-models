def rhs(t, y, params):
    """
    Right-hand side function for a CSTR with an irreversible reaction 2A -> B.

    Assumptions:
    1.  Perfect mixing in the CSTR.
    2.  Constant liquid volume V.
    3.  Isothermal operation (rate constant k is constant).
    4.  Constant liquid density (implies constant volumetric flow rate F for constant V).
    5.  Irreversible reaction 2A -> B.
    6.  Reaction is second order in A, with rate r = k*C_A**2.
    7.  No other reactions occur.
    8.  No phase changes.

    Parameters
    ----------
    t : float
        Current time (s). (Not used in this steady-state model, but required by solve_ivp).
    y : list or numpy.array
        State vector, y = [C_A, C_B] (mol/m^3).
        C_A: Concentration of species A.
        C_B: Concentration of species B.
    params : dict
        Dictionary of parameters:
        F : Volumetric flow rate (m^3/s).
        V : Reactor liquid volume (m^3).
        k : Reaction rate constant (m^3/(mol*s)).
        CAin : Inlet concentration of species A (mol/m^3).
        CBin : Inlet concentration of species B (mol/m^3).

    Returns
    -------
    list
        Derivatives of the state variables, [dC_A/dt, dC_B/dt] (mol/(m^3*s)).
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

    # Calculate net generation/consumption rates for each species (mol/(m^3*s))
    # For 2A -> B, stoichiometric coefficients are -2 for A and +1 for B.
    R_A = -2 * r  # Consumption of A
    R_B = +1 * r  # Production of B

    # Mole balance equations for a CSTR (d(VC)/dt = F_in*C_in - F_out*C_out + V*R)
    # Since V is constant, dC/dt = (F/V)*C_in - (F/V)*C + R
    dC_A_dt = (F/V) * (CAin - C_A) + R_A
    dC_B_dt = (F/V) * (CBin - C_B) + R_B

    return [dC_A_dt, dC_B_dt]
def rhs(t, y, params):
    """
    Calculates the right-hand side of the differential equations for two CSTRs in series
    with recycle for an irreversible first-order reaction A -> B.

    Assumptions:
    1.  Constant liquid density: Volumetric flow rates are additive and constant throughout sections.
    2.  Perfect mixing: Outlet concentrations are identical to reactor concentrations.
    3.  Isothermal operation: Reaction rate constant 'k' is constant.
    4.  Irreversible first-order reaction A -> B: Rate of consumption of A is -k*CA,
        rate of formation of B is +k*CA.
    5.  No volume change on reaction.

    Parameters:
    t : float
        Current time (s).
    y : list or numpy array
        State vector [CA1, CB1, CA2, CB2] (mol/m^3).
        CA1, CB1: Concentrations in Reactor 1.
        CA2, CB2: Concentrations in Reactor 2.
    params : dict
        Dictionary of parameters with keys:
        F0 (m^3/s): Fresh feed volumetric flow rate.
        R (m^3/s): Recycle volumetric flow rate.
        V1 (m^3): Volume of Reactor 1.
        V2 (m^3): Volume of Reactor 2.
        k (1/s): Reaction rate constant.
        CA0 (mol/m^3): Inlet concentration of A in fresh feed.
        CB0 (mol/m^3): Inlet concentration of B in fresh feed.

    Returns:
    dydt : list
        List of derivatives [dCA1/dt, dCB1/dt, dCA2/dt, dCB2/dt] (mol/(m^3*s)).
    """
    # Unpack state variables
    CA1, CB1, CA2, CB2 = y

    # Unpack parameters
    F0 = params['F0']
    R = params['R']
    V1 = params['V1']
    V2 = params['V2']
    k = params['k']
    CA0 = params['CA0']
    CB0 = params['CB0']

    # Calculate total volumetric flow rate into CSTR 1 (and CSTR 2)
    F_total = F0 + R

    # Calculate concentrations entering CSTR 1 after mixing fresh feed and recycle
    # (Mole balance at mixing point: F0*C_feed + R*C_recycle = F_total*C_mixed)
    CA_in1 = (F0 * CA0 + R * CA2) / F_total
    CB_in1 = (F0 * CB0 + R * CB2) / F_total

    # Reaction rates
    # r_A = -k * CA
    # r_B = +k * CA (stoichiometry A -> B)

    # Mole balance for CSTR 1 (V1 * dC/dt = F_in * C_in - F_out * C_out + V * r)
    dCA1_dt = (F_total * CA_in1 - F_total * CA1 + V1 * (-k * CA1)) / V1
    dCB1_dt = (F_total * CB_in1 - F_total * CB1 + V1 * (k * CA1)) / V1

    # Mole balance for CSTR 2 (inlet is outlet of CSTR 1)
    dCA2_dt = (F_total * CA1 - F_total * CA2 + V2 * (-k * CA2)) / V2
    dCB2_dt = (F_total * CB1 - F_total * CB2 + V2 * (k * CA2)) / V2

    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]
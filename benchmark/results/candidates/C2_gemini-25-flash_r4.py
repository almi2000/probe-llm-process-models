def rhs(t, y, params):
    """
    Calculates the right-hand side of the ODEs for two CSTRs in series with recycle.

    Assumptions:
    1.  Constant liquid density throughout the system. This implies volumetric flow
        rates are additive and constant through each reactor.
    2.  Perfect mixing in both CSTRs. Outlet concentrations are equal to reactor concentrations.
    3.  Isothermal operation, so the rate constant 'k' is constant.
    4.  Irreversible first-order reaction A -> B.
    5.  Constant reactor volumes V1 and V2.

    Args:
        t (float): Current time (s). Not used in this function as the system is
                   time-invariant, but required by solve_ivp signature.
        y (list or np.array): State vector [CA1, CB1, CA2, CB2] (mol/m^3).
                              CA1, CB1: Concentrations in Reactor 1.
                              CA2, CB2: Concentrations in Reactor 2.
        params (dict): Dictionary of parameters with keys:
                       F0 (float): Fresh feed volumetric flow rate (m^3/s).
                       R (float): Recycle volumetric flow rate (m^3/s).
                       V1 (float): Volume of Reactor 1 (m^3).
                       V2 (float): Volume of Reactor 2 (m^3).
                       k (float): First-order reaction rate constant (1/s).
                       CA0 (float): Inlet concentration of A in fresh feed (mol/m^3).
                       CB0 (float): Inlet concentration of B in fresh feed (mol/m^3).

    Returns:
        list: A list of the derivatives [dCA1/dt, dCB1/dt, dCA2/dt, dCB2/dt] (mol/(m^3*s)).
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

    # Calculate total flow rate into Reactor 1 (and Reactor 2)
    F_total = F0 + R

    # --- Reactor 1 Balances ---
    # Inlet concentrations to Reactor 1 after mixing fresh feed and recycle
    # (F0 * CA0 + R * CA2) / (F0 + R)
    # (F0 * CB0 + R * CB2) / (F0 + R)

    # Reaction rates in Reactor 1
    rA1 = -k * CA1  # Consumption of A
    rB1 = k * CA1   # Production of B

    # ODE for CA1
    dCA1_dt = (F0 * CA0 + R * CA2 - F_total * CA1 + V1 * rA1) / V1

    # ODE for CB1
    dCB1_dt = (F0 * CB0 + R * CB2 - F_total * CB1 + V1 * rB1) / V1

    # --- Reactor 2 Balances ---
    # Inlet concentrations to Reactor 2 are the outlet concentrations of Reactor 1
    # CA_in2 = CA1
    # CB_in2 = CB1

    # Reaction rates in Reactor 2
    rA2 = -k * CA2  # Consumption of A
    rB2 = k * CA2   # Production of B

    # ODE for CA2
    dCA2_dt = (F_total * CA1 - F_total * CA2 + V2 * rA2) / V2

    # ODE for CB2
    dCB2_dt = (F_total * CB1 - F_total * CB2 + V2 * rB2) / V2

    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]
def rhs(t, y, params):
    """
    Right-hand side function for a system of two CSTRs in series with recycle.

    Assumptions:
    1.  Perfectly mixed CSTRs: Outlet concentrations are equal to the concentrations inside the reactor.
    2.  Isothermal operation: Rate constant 'k' is constant.
    3.  Constant liquid density: Volumetric flow rates are additive and constant throughout the system.
    4.  Constant liquid volumes: V1 and V2 are constant.
    5.  Irreversible first-order reaction A -> B: Rate of reaction r_A = -k * CA, r_B = k * CA.

    Parameters
    ----------
    t : float
        Current time (s).
    y : array_like
        State vector [CA1, CB1, CA2, CB2] (mol/m^3).
        CA1, CB1: Concentrations in Reactor 1.
        CA2, CB2: Concentrations in Reactor 2.
    params : dict
        Dictionary of parameters with keys:
        F0 : Fresh feed volumetric flow rate (m^3/s)
        R : Recycle volumetric flow rate (m^3/s)
        V1 : Volume of Reactor 1 (m^3)
        V2 : Volume of Reactor 2 (m^3)
        k : Reaction rate constant (1/s)
        CA0 : Inlet concentration of A in fresh feed (mol/m^3)
        CB0 : Inlet concentration of B in fresh feed (mol/m^3)

    Returns
    -------
    dydt : list
        List of derivatives [dCA1/dt, dCB1/dt, dCA2/dt, dCB2/dt] (mol/(m^3*s)).
    """
    # Extract state variables
    CA1, CB1, CA2, CB2 = y

    # Extract parameters
    F0 = params['F0']
    R = params['R']
    V1 = params['V1']
    V2 = params['V2']
    k = params['k']
    CA0 = params['CA0']
    CB0 = params['CB0']

    # Calculate total flow rate into Reactor 1 (and subsequently Reactor 2)
    F_total = F0 + R

    # Calculate concentrations in the mixed stream entering Reactor 1
    # This stream is a mixture of fresh feed (F0, CA0, CB0) and recycle (R, CA2, CB2)
    CA_mix = (F0 * CA0 + R * CA2) / F_total
    CB_mix = (F0 * CB0 + R * CB2) / F_total

    # Reaction rates
    # For A: r_A = -k * CA
    # For B: r_B = k * CA

    # Differential equations for Reactor 1
    # d(V1*CA1)/dt = F_total * CA_mix - F_total * CA1 + r_A * V1
    dCA1dt = (F_total / V1) * (CA_mix - CA1) - k * CA1
    # d(V1*CB1)/dt = F_total * CB_mix - F_total * CB1 + r_B * V1
    dCB1dt = (F_total / V1) * (CB_mix - CB1) + k * CA1

    # Differential equations for Reactor 2
    # Inlet concentrations for Reactor 2 are the outlet concentrations from Reactor 1
    # d(V2*CA2)/dt = F_total * CA1 - F_total * CA2 + r_A * V2
    dCA2dt = (F_total / V2) * (CA1 - CA2) - k * CA2
    # d(V2*CB2)/dt = F_total * CB1 - F_total * CB2 + r_B * V2
    dCB2dt = (F_total / V2) * (CB1 - CB2) + k * CA2

    return [dCA1dt, dCB1dt, dCA2dt, dCB2dt]
import numpy as np

def rhs(t, y, params):
    """
    Calculates the right-hand side of the differential equations for two CSTRs in series with recycle.

    Assumptions:
    1.  Perfectly mixed CSTRs: Outlet concentrations are equal to the tank concentrations.
    2.  Isothermal operation: The reaction rate constant 'k' is constant.
    3.  Constant liquid density: Volumetric flow rates are additive and constant throughout the reactors.
        No volume change occurs due to the reaction.
    4.  Irreversible first-order reaction: A -> B.

    Args:
        t (float): Current time (s).
        y (list or np.array): State vector [CA1, CB1, CA2, CB2] (mol/m^3).
                              CA1, CB1: Concentrations in Reactor 1.
                              CA2, CB2: Concentrations in Reactor 2.
        params (dict): Dictionary of parameters with the following keys:
                       F0 (float): Volumetric flow rate of fresh feed (m^3/s).
                       R (float): Volumetric flow rate of recycle stream (m^3/s).
                       V1 (float): Volume of CSTR 1 (m^3).
                       V2 (float): Volume of CSTR 2 (m^3).
                       k (float): Reaction rate constant (1/s).
                       CA0 (float): Inlet concentration of A in fresh feed (mol/m^3).
                       CB0 (float): Inlet concentration of B in fresh feed (mol/m^3).

    Returns:
        list: Derivatives [dCA1/dt, dCB1/dt, dCA2/dt, dCB2/dt] (mol/(m^3*s)).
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

    # Calculate the total volumetric flow rate through the reactors
    # (Fresh feed + Recycle stream)
    F_reactor = F0 + R

    # Calculate concentrations entering Reactor 1 after mixing the fresh feed and recycle stream.
    # This is a mole balance at the mixing point.
    CA_mix = (F0 * CA0 + R * CA2) / F_reactor
    CB_mix = (F0 * CB0 + R * CB2) / F_reactor

    # Reaction rates for species A and B in Reactor 1
    # For A -> B, rate of disappearance of A = -k*CA, rate of formation of B = k*CA
    rA1 = -k * CA1
    rB1 = k * CA1

    # Mole balances for Reactor 1 (dC/dt = (F_in*C_in - F_out*C_out + V*r) / V)
    dCA1_dt = (F_reactor * CA_mix - F_reactor * CA1 + V1 * rA1) / V1
    dCB1_dt = (F_reactor * CB_mix - F_reactor * CB1 + V1 * rB1) / V1

    # Reaction rates for species A and B in Reactor 2
    rA2 = -k * CA2
    rB2 = k * CA2

    # Mole balances for Reactor 2
    # The inlet concentrations to Reactor 2 are the outlet concentrations from Reactor 1
    dCA2_dt = (F_reactor * CA1 - F_reactor * CA2 + V2 * rA2) / V2
    dCB2_dt = (F_reactor * CB1 - F_reactor * CB2 + V2 * rB2) / V2

    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]
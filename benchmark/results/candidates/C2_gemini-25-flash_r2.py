import numpy as np

def rhs(t, y, params):
    """
    Calculates the right-hand side of the differential equations for two CSTRs in series
    with recycle and a first-order reaction A -> B.

    Assumptions:
    1.  Constant liquid density, so volumetric flow rates are additive and constant
        throughout the system (no volume change on mixing or reaction).
    2.  Perfect mixing in both CSTRs, meaning outlet concentrations are uniform
        and equal to the reactor's bulk concentration.
    3.  Isothermal operation, so the rate constant 'k' is constant.
    4.  Irreversible first-order reaction A -> B.

    Parameters
    ----------
    t : float
        Current time (s).
    y : array_like
        State vector [CA1, CB1, CA2, CB2] (mol/m^3).
        CA1, CB1: Concentrations in Reactor 1.
        CA2, CB2: Concentrations in Reactor 2.
    params : dict
        Dictionary of parameters with the following keys:
        F0 : float, volumetric flow rate of fresh feed (m^3/s)
        R  : float, volumetric flow rate of recycle stream (m^3/s)
        V1 : float, volume of Reactor 1 (m^3)
        V2 : float, volume of Reactor 2 (m^3)
        k  : float, first-order reaction rate constant (1/s)
        CA0: float, inlet concentration of A in fresh feed (mol/m^3)
        CB0: float, inlet concentration of B in fresh feed (mol/m^3)

    Returns
    -------
    dydt : list
        List of derivatives [dCA1/dt, dCB1/dt, dCA2/dt, dCB2/dt].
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

    # Calculate total flow rate into Reactor 1 (and subsequently Reactor 2)
    F_total = F0 + R

    # Calculate inlet concentrations to Reactor 1 (after mixing fresh feed and recycle)
    # This is a weighted average based on flow rates
    CA_in1 = (F0 * CA0 + R * CA2) / F_total
    CB_in1 = (F0 * CB0 + R * CB2) / F_total

    # Reaction rates
    # Rate of consumption of A = k * CA
    # Rate of formation of B = k * CA
    rA1 = -k * CA1  # Rate of change of A due to reaction in R1
    rB1 = k * CA1   # Rate of change of B due to reaction in R1
    rA2 = -k * CA2  # Rate of change of A due to reaction in R2
    rB2 = k * CA2   # Rate of change of B due to reaction in R2

    # Differential equations for CSTR 1
    # d(V*CA1)/dt = F_in * CA_in - F_out * CA1 + V * rA1
    dCA1_dt = (F_total * CA_in1 - F_total * CA1 + V1 * rA1) / V1
    dCB1_dt = (F_total * CB_in1 - F_total * CB1 + V1 * rB1) / V1

    # Differential equations for CSTR 2
    # Inlet concentrations to R2 are outlet concentrations from R1
    # d(V*CA2)/dt = F_in * CA1 - F_out * CA2 + V * rA2
    dCA2_dt = (F_total * CA1 - F_total * CA2 + V2 * rA2) / V2
    dCB2_dt = (F_total * CB1 - F_total * CB2 + V2 * rB2) / V2

    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]
import numpy as np

def rhs(t, y, params):
    """
    Calculates the right-hand side of the ODEs for two CSTRs in series with recycle.

    Assumptions:
    1. Perfect mixing in both CSTRs: Outlet concentrations are identical to reactor contents.
    2. Isothermal operation: Reaction rate constant 'k' is constant.
    3. Constant liquid density: Volumetric flow rates are additive and conserved throughout the system.
       This implies that the total volumetric flow rate into a reactor equals the total
       volumetric flow rate out of that reactor, and volumes V1, V2 remain constant.
    4. Irreversible first-order reaction A -> B: Rate = k * CA.
    5. Constant reactor volumes V1 and V2.

    Parameters:
        t (float): Current time (s).
        y (list or np.array): State vector [CA1, CB1, CA2, CB2] (mol/m^3).
        params (dict): Dictionary of parameters with keys:
            F0 (float): Fresh feed volumetric flow rate (m^3/s).
            R (float): Recycle volumetric flow rate (m^3/s).
            V1 (float): Volume of CSTR 1 (m^3).
            V2 (float): Volume of CSTR 2 (m^3).
            k (float): First-order reaction rate constant (1/s).
            CA0 (float): Inlet concentration of A in fresh feed (mol/m^3).
            CB0 (float): Inlet concentration of B in fresh feed (mol/m^3).

    Returns:
        np.array: Array of derivatives [dCA1/dt, dCB1/dt, dCA2/dt, dCB2/dt] (mol/(m^3*s)).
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

    # Calculate total flow rate into CSTR 1 (and subsequently CSTR 2)
    F_total = F0 + R

    # Calculate inlet concentrations to CSTR 1 (after mixing fresh feed and recycle)
    # Mass balance for A at mixing point: F0*CA0 + R*CA2 = F_total * CA_in1
    CA_in1 = (F0 * CA0 + R * CA2) / F_total
    # Mass balance for B at mixing point: F0*CB0 + R*CB2 = F_total * CB_in1
    CB_in1 = (F0 * CB0 + R * CB2) / F_total

    # Reaction rates
    rA1 = -k * CA1  # Rate of A consumption in CSTR 1
    rB1 = k * CA1   # Rate of B production in CSTR 1
    rA2 = -k * CA2  # Rate of A consumption in CSTR 2
    rB2 = k * CA2   # Rate of B production in CSTR 2

    # ODEs for CSTR 1
    # d(V1*CA1)/dt = F_total * CA_in1 - F_total * CA1 + V1 * rA1
    # Since V1 is constant: V1 * dCA1/dt = F_total * (CA_in1 - CA1) + V1 * rA1
    dCA1dt = (F_total * (CA_in1 - CA1) + V1 * rA1) / V1
    dCB1dt = (F_total * (CB_in1 - CB1) + V1 * rB1) / V1

    # ODEs for CSTR 2
    # d(V2*CA2)/dt = F_total * CA1 - F_total * CA2 + V2 * rA2
    # Since V2 is constant: V2 * dCA2/dt = F_total * (CA1 - CA2) + V2 * rA2
    dCA2dt = (F_total * (CA1 - CA2) + V2 * rA2) / V2
    dCB2dt = (F_total * (CB1 - CB2) + V2 * rB2) / V2

    return np.array([dCA1dt, dCB1dt, dCA2dt, dCB2dt])
def rhs(t, y, params):
    """
    Calculates the time derivatives of concentrations for a CSTR.

    Assumptions:
    1.  Constant liquid volume V.
    2.  Perfectly mixed reactor (outlet concentrations equal to reactor concentrations).
    3.  Isothermal operation (rate constant k is constant).
    4.  Constant liquid density.
    5.  Irreversible first-order reaction A -> B.

    Args:
        t (float): Current time (unused in this time-invariant system, but required by solve_ivp).
        y (list or np.array): State vector [C_A, C_B] in mol/m^3.
        params (dict): Dictionary of parameters with keys:
                       'F' (float): Volumetric flow rate (m^3/s).
                       'V' (float): Reactor volume (m^3).
                       'k' (float): Reaction rate constant (1/s).
                       'CAin' (float): Inlet concentration of A (mol/m^3).
                       'CBin' (float): Inlet concentration of B (mol/m^3).

    Returns:
        list: Time derivatives [dCA/dt, dCB/dt] in mol/(m^3*s).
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

    # Calculate reaction rate for A (consumption)
    # -r_A = k * C_A (mol/(m^3*s))
    # r_A = -k * C_A (mol/(m^3*s))
    reaction_rate_A = -k * C_A

    # Calculate reaction rate for B (formation)
    # r_B = k * C_A (mol/(m^3*s))
    reaction_rate_B = k * C_A

    # Species balance for A: V * dCA/dt = F * CAin - F * CA + V * r_A
    # dCA/dt = (F/V) * (CAin - CA) + r_A
    dCA_dt = (F / V) * (CAin - C_A) + reaction_rate_A

    # Species balance for B: V * dCB/dt = F * CBin - F * CB + V * r_B
    # dCB/dt = (F/V) * (CBin - CB) + r_B
    dCB_dt = (F / V) * (CBin - C_B) + reaction_rate_B

    return [dCA_dt, dCB_dt]
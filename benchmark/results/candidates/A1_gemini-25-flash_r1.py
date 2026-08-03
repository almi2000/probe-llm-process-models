def rhs(t, y, params):
    """
    Calculates the time derivatives of concentrations in a continuous stirred-tank reactor (CSTR).

    Assumptions:
    1.  Perfectly mixed: Reactor concentrations are uniform and equal to outlet concentrations.
    2.  Constant liquid volume V: Simplifies mass balance, accumulation is dC/dt.
    3.  Isothermal: Rate constant k is constant.
    4.  Constant liquid density: Volumetric flow rates are additive and constant.
    5.  Irreversible first-order reaction A -> B: Rate = k * C_A.
    6.  Stoichiometry 1:1 for A -> B.

    Parameters
    ----------
    t : float
        Current time (not explicitly used in this time-invariant ODE system, but required by solve_ivp).
    y : list or numpy.ndarray
        Current state vector [C_A, C_B] in mol/m^3.
        C_A = y[0]
        C_B = y[1]
    params : dict
        Dictionary of parameters with the following keys (SI units):
        F : Volumetric flow rate (m^3/s)
        V : Reactor volume (m^3)
        k : Reaction rate constant (1/s)
        CAin : Inlet concentration of species A (mol/m^3)
        CBin : Inlet concentration of species B (mol/m^3)

    Returns
    -------
    list
        Time derivatives of the concentrations [dC_A/dt, dC_B/dt] in mol/(m^3*s).
    """
    # Extract state variables
    C_A = y[0]
    C_B = y[1]

    # Extract parameters
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # Calculate reaction rate (consumption of A, production of B)
    # Assumption 5: Irreversible first-order reaction A -> B
    reaction_rate_A = k * C_A

    # Mass balance for species A: Accumulation = In - Out - Consumption
    # d(V*C_A)/dt = F*CAin - F*C_A - V*k*C_A
    # Assumption 2: V is constant, so V*dC_A/dt = F*CAin - F*C_A - V*k*C_A
    dCA_dt = (F / V) * (CAin - C_A) - reaction_rate_A

    # Mass balance for species B: Accumulation = In - Out + Production
    # d(V*C_B)/dt = F*CBin - F*C_B + V*k*C_A
    # Assumption 2: V is constant, so V*dC_B/dt = F*CBin - F*C_B + V*k*C_A
    # Assumption 6: Stoichiometry 1:1, so production rate of B is equal to consumption rate of A
    dCB_dt = (F / V) * (CBin - C_B) + reaction_rate_A

    return [dCA_dt, dCB_dt]
def rhs(t, y, params):
    """
    Calculates the time derivatives of concentrations for a CSTR.

    Assumptions:
    1.  Perfect mixing: Reactor concentrations are uniform and equal to outlet concentrations.
    2.  Constant liquid volume V: Inlet and outlet volumetric flow rates are equal (F).
    3.  Isothermal operation: Rate constant k is constant.
    4.  Constant liquid density: Volumetric flow rates can be used directly in mass balances.
    5.  Irreversible first-order reaction A -> B: Rate of reaction is k * C_A.

    Parameters
    ----------
    t : float
        Current time (s). Not used in this specific model as it's time-invariant,
        but required by scipy.integrate.solve_ivp.
    y : list or array_like
        Current state vector [C_A, C_B] in mol/m^3.
        C_A: Concentration of species A.
        C_B: Concentration of species B.
    params : dict
        Dictionary containing reactor parameters:
        F : float, volumetric flow rate (m^3/s)
        V : float, reactor volume (m^3)
        k : float, first-order reaction rate constant (1/s)
        CAin : float, inlet concentration of species A (mol/m^3)
        CBin : float, inlet concentration of species B (mol/m^3)

    Returns
    -------
    list
        Time derivatives [dC_A/dt, dC_B/dt] in mol/(m^3*s).
    """
    # Unpack state variables
    C_A, C_B = y

    # Unpack parameters
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # Calculate reaction rates
    # Rate of consumption of A (negative because it's consumed)
    r_A = -k * C_A
    # Rate of formation of B (positive because it's formed from A)
    r_B = k * C_A

    # Mass balance for species A: d(V*C_A)/dt = F*CAin - F*C_A + V*r_A
    # Since V is constant, V * dC_A/dt = F*CAin - F*C_A + V*r_A
    dC_A_dt = (F * CAin - F * C_A + V * r_A) / V
    # Simplified: dC_A_dt = (F/V) * (CAin - C_A) - k * C_A

    # Mass balance for species B: d(V*C_B)/dt = F*CBin - F*C_B + V*r_B
    # Since V is constant, V * dC_B/dt = F*CBin - F*C_B + V*r_B
    dC_B_dt = (F * CBin - F * C_B + V * r_B) / V
    # Simplified: dC_B_dt = (F/V) * (CBin - C_B) + k * C_A

    return [dC_A_dt, dC_B_dt]
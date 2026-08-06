def rhs(t, y, params):
    """
    Calculates the right-hand side of the ODEs for an isothermal, perfectly mixed CSTR
    with the Van de Vusse reaction scheme.

    Assumptions:
    1.  Isothermal conditions: Reaction rate constants (k1, k2, k3) are constant.
    2.  Perfectly mixed: Concentrations inside the reactor are uniform and equal to outlet concentrations.
    3.  Constant liquid volume V: Inlet volumetric flow rate F equals outlet volumetric flow rate.
    4.  Constant liquid density: Volumetric flow rates can be used directly in mole balances.
    5.  Irreversible reactions: Reactions proceed only in the forward direction.

    Parameters
    ----------
    t : float
        Current time (s).
    y : list or numpy.ndarray
        State vector [C_A, C_B, C_C, C_D] (mol/m^3).
    params : dict
        Dictionary of parameters with keys:
        F : Volumetric flow rate (m^3/s)
        V : Reactor liquid volume (m^3)
        k1 : Rate constant for A -> B (1/s)
        k2 : Rate constant for B -> C (1/s)
        k3 : Rate constant for 2A -> D (m^3/(mol*s))
        CAin : Inlet concentration of A (mol/m^3)
        CBin : Inlet concentration of B (mol/m^3)
        CCin : Inlet concentration of C (mol/m^3)
        CDin : Inlet concentration of D (mol/m^3)

    Returns
    -------
    list
        List of derivatives [dCA/dt, dCB/dt, dCC/dt, dCD/dt] (mol/(m^3*s)).
    """
    # Unpack state variables
    CA, CB, CC, CD = y

    # Unpack parameters
    F = params['F']
    V = params['V']
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']

    # Calculate reaction rates
    r1 = k1 * CA      # A -> B, first order in A
    r2 = k2 * CB      # B -> C, first order in B
    r3 = k3 * CA**2   # 2A -> D, second order in A

    # Calculate derivatives based on mole balances for each species
    # General balance: V * dCi/dt = F * (Ci_in - Ci) + V * sum(nu_ij * rj)
    # dCi/dt = (F/V) * (Ci_in - Ci) + sum(nu_ij * rj)
    
    # Species A: Consumed by r1 (-1) and r3 (-2)
    dCA_dt = (F/V) * (CAin - CA) - r1 - 2 * r3

    # Species B: Produced by r1 (+1), consumed by r2 (-1)
    dCB_dt = (F/V) * (CBin - CB) + r1 - r2

    # Species C: Produced by r2 (+1)
    dCC_dt = (F/V) * (CCin - CC) + r2

    # Species D: Produced by r3 (+1)
    dCD_dt = (F/V) * (CDin - CD) + r3

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]
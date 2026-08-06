def rhs(t, y, params):
    """
    Calculates the right-hand side of the ordinary differential equations for an
    isothermal, perfectly mixed Continuous Stirred-Tank Reactor (CSTR).

    Assumptions:
    1.  Isothermal: Reaction rate constants (k1, k2, k3, k4) are constant.
    2.  Perfectly mixed: Outlet concentrations are equal to reactor concentrations.
    3.  Constant liquid volume V: Simplifies the balance equations.
    4.  Constant liquid density: Volumetric flow rates are constant (F_in = F_out = F).
    5.  Mass-action kinetics: Rate laws are given as r = k * product(C_i^nu_i).
    6.  Irreversible reactions: Rates are always positive as given.

    Args:
        t (float): Current time (s).
        y (list or np.array): Current state vector [C_A, C_B, C_C, C_D, C_E] (mol/m^3).
        params (dict): Dictionary of parameters with keys:
                       F (volumetric flow rate, m^3/s)
                       V (reactor volume, m^3)
                       k1, k2, k3, k4 (reaction rate constants, SI units)
                       CAin, CBin, CCin, CDin, CEin (inlet concentrations, mol/m^3)

    Returns:
        list: List of derivatives [dCA/dt, dCB/dt, dCC/dt, dCD/dt, dCE/dt] (mol/(m^3*s)).
    """
    # Unpack state variables
    C_A, C_B, C_C, C_D, C_E = y

    # Unpack parameters
    F = params['F']
    V = params['V']
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    k4 = params['k4']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    CEin = params['CEin']

    # Calculate reaction rates based on mass-action kinetics
    # R1: 2 B -> C + 2 E     with r1 = k1 * C_B**2
    # R2: A   -> E           with r2 = k2 * C_A
    # R3: B   -> C + D       with r3 = k3 * C_B
    # R4: B   -> A + D       with r4 = k4 * C_B
    r1 = k1 * C_B**2
    r2 = k2 * C_A
    r3 = k3 * C_B
    r4 = k4 * C_B

    # Calculate net generation rates (mol/(m^3*s)) for each species
    # Net generation = sum( (stoichiometric_coeff_product - stoichiometric_coeff_reactant) * r_j )
    # Species A: consumed by R2 (-1), produced by R4 (+1)
    R_A_net = -r2 + r4
    # Species B: consumed by R1 (-2), consumed by R3 (-1), consumed by R4 (-1)
    R_B_net = -2 * r1 - r3 - r4
    # Species C: produced by R1 (+1), produced by R3 (+1)
    R_C_net = r1 + r3
    # Species D: produced by R3 (+1), produced by R4 (+1)
    R_D_net = r3 + r4
    # Species E: produced by R1 (+2), produced by R2 (+1)
    R_E_net = 2 * r1 + r2

    # Calculate the derivatives (species mole balances)
    # dCi/dt = (F/V) * (Ci_in - Ci) + Ri_net
    dCA_dt = (F/V) * (CAin - C_A) + R_A_net
    dCB_dt = (F/V) * (CBin - C_B) + R_B_net
    dCC_dt = (F/V) * (CCin - C_C) + R_C_net
    dCD_dt = (F/V) * (CDin - C_D) + R_D_net
    dCE_dt = (F/V) * (CEin - C_E) + R_E_net

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]
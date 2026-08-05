def rhs(t, y, params):
    """
    Calculates the right-hand side of the differential equations for a CSTR.

    Args:
        t (float): Current time (s).
        y (list or array): State vector [C_A, C_B] (mol/m^3).
            C_A: Concentration of species A.
            C_B: Concentration of species B.
        params (dict): Dictionary of parameters.
            F (float): Volumetric flow rate (m^3/s).
            V (float): Reactor volume (m^3).
            k (float): Reaction rate constant (m^3/mol/s).
            CAin (float): Inlet concentration of A (mol/m^3).
            CBin (float): Inlet concentration of B (mol/m^3).

    Returns:
        list: Derivatives [dC_A/dt, dC_B/dt] (mol/m^3/s).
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

    # Assumption: Volumetric flow rate F is constant and equal for inlet and outlet streams.
    # This is consistent with the problem statements of constant liquid volume and constant liquid density.

    # Calculate the volumetric reaction rate (mol of reaction per m^3 per s)
    # The problem states r = k * C_A**2
    reaction_rate_mol_per_m3_s = k * C_A**2

    # Mole balance for species A: dC_A/dt = (F/V)*(CAin - C_A) + r_A
    # For the reaction 2A -> B, 2 moles of A are consumed for every mole of reaction.
    r_A = -2 * reaction_rate_mol_per_m3_s
    dC_A_dt = (F/V) * (CAin - C_A) + r_A

    # Mole balance for species B: dC_B/dt = (F/V)*(CBin - C_B) + r_B
    # For the reaction 2A -> B, 1 mole of B is produced for every mole of reaction.
    r_B = +1 * reaction_rate_mol_per_m3_s
    dC_B_dt = (F/V) * (CBin - C_B) + r_B

    # Return the derivatives
    return [dC_A_dt, dC_B_dt]
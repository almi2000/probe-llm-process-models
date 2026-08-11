def rhs(t, y, params):
    """
    Right-hand side for CSTR with first-order reaction A -> B.

    Assumptions:
    - Constant reactor volume and constant density
    - Perfect mixing
    - First-order irreversible reaction: A -> B with 1:1 stoichiometry
    - Isothermal operation
    """
    C_A, C_B = y
    F = params['F']          # volumetric flow rate (m^3/s)
    V = params['V']          # reactor volume (m^3)
    k = params['k']          # first-order rate constant (1/s)
    CAin = params['CAin']    # inlet concentration A (mol/m^3)
    CBin = params['CBin']    # inlet concentration B (mol/m^3)

    # Mass balance A: (inlet - outlet)/V - reaction term
    dCA_dt = (F / V) * (CAin - C_A) - k * C_A

    # Mass balance B: (inlet - outlet)/V + reaction term (stoichiometry 1:1)
    dCB_dt = (F / V) * (CBin - C_B) + k * C_A

    return [dCA_dt, dCB_dt]

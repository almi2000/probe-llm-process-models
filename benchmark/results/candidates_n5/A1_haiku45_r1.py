def rhs(t, y, params):
    """
    CSTR with first-order reaction A -> B.
    State: y = [C_A, C_B] (mol/m^3)
    Assumptions: perfect mixing, constant V and density, isothermal, irreversible reaction.
    """
    C_A, C_B = y
    F = params['F']      # volumetric flow rate (m^3/s)
    V = params['V']      # reactor volume (m^3)
    k = params['k']      # reaction rate constant (1/s)
    CAin = params['CAin']  # inlet concentration A (mol/m^3)
    CBin = params['CBin']  # inlet concentration B (mol/m^3)

    # Mass balance for A: dCA/dt = (F/V)*(CAin - CA) - k*CA
    dCA_dt = (F / V) * (CAin - C_A) - k * C_A

    # Mass balance for B: dCB/dt = (F/V)*(CBin - CB) + k*CA
    dCB_dt = (F / V) * (CBin - C_B) + k * C_A

    return [dCA_dt, dCB_dt]

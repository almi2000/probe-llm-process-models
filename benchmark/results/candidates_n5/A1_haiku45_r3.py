def rhs(t, y, params):
    """
    CSTR mass balance ODEs.

    Assumptions: perfect mixing, isothermal, constant volume, constant density,
    irreversible first-order reaction A -> B with stoichiometry A -> B.
    """
    C_A, C_B = y
    F = params['F']        # volumetric flow rate (m^3/s)
    V = params['V']        # reactor volume (m^3)
    k = params['k']        # reaction rate constant (1/s)
    CAin = params['CAin']  # inlet concentration A (mol/m^3)
    CBin = params['CBin']  # inlet concentration B (mol/m^3)

    # Mass balances: (inlet - outlet)/V + generation/consumption
    dCadt = (F / V) * (CAin - C_A) - k * C_A
    dCbdt = (F / V) * (CBin - C_B) + k * C_A

    return [dCadt, dCbdt]

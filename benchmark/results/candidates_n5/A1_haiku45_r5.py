def rhs(t, y, params):
    """
    RHS for CSTR with first-order reaction A -> B.

    Assumptions:
    - Perfect mixing, constant volume, constant density
    - Isothermal operation, steady volumetric flow
    - First-order irreversible reaction: A -> B with rate -k*CA
    - State y = [C_A, C_B] in mol/m^3
    """
    C_A, C_B = y

    F = params['F']        # volumetric flow rate (m^3/s)
    V = params['V']        # reactor volume (m^3)
    k = params['k']        # reaction rate constant (1/s)
    CAin = params['CAin']  # inlet conc A (mol/m^3)
    CBin = params['CBin']  # inlet conc B (mol/m^3)

    # Mass balance: accumulation = input - output + reaction
    dCA_dt = (F/V) * (CAin - C_A) - k * C_A
    dCB_dt = (F/V) * (CBin - C_B) + k * C_A

    return [dCA_dt, dCB_dt]

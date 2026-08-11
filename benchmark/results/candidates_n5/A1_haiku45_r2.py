def rhs(t, y, params):
    """
    Right-hand side function for CSTR with reaction A -> B.

    Assumptions:
    - Perfect mixing (CSTR)
    - Constant volume V and liquid density
    - Isothermal conditions (constant k)
    - Irreversible first-order reaction: A -> B with 1:1 stoichiometry
    - No side reactions
    """
    C_A, C_B = y
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # CSTR mass balances: accumulation = inlet - outlet +/- reaction
    dC_A_dt = (F/V) * (CAin - C_A) - k * C_A
    dC_B_dt = (F/V) * (CBin - C_B) + k * C_A

    return [dC_A_dt, dC_B_dt]

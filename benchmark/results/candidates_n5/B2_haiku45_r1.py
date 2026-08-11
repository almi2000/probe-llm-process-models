def rhs(t, y, params):
    """
    Differential equations for a semi-batch stirred reactor.

    Assumptions:
    - Perfect mixing and isothermal operation
    - Constant liquid density
    - First-order irreversible reaction A -> B
    """
    C_A, C_B, V = y
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    dV_dt = Fin
    dC_A_dt = (Fin / V) * (CAin - C_A) - k * C_A
    dC_B_dt = (Fin / V) * (CBin - C_B) + k * C_A

    return [dC_A_dt, dC_B_dt, dV_dt]

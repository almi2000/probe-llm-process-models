def rhs(t, y, params):
    """
    Semi-batch reactor with feed inlet, no outflow, A -> B first-order reaction.
    Assumptions: constant liquid density, perfectly mixed, isothermal.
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

def rhs(t, y, params):
    """
    Semi-batch stirred reactor ODE system.
    State: y = [C_A, C_B, V] (concentrations in mol/m3, volume in m3)

    Assumptions:
    - Perfect mixing, isothermal
    - Constant density; reaction A -> B stoichiometry 1:1
    - No outlet flow; volume increases only due to inlet feed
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

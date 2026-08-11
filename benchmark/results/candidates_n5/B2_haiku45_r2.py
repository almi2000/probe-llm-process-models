def rhs(t, y, params):
    """
    Right-hand side for semi-batch stirred reactor: A -> B (first-order).
    State vector y = [C_A, C_B, V] (concentrations in mol/m3, volume in m3).
    """
    # Assumptions: constant density, perfect mixing, isothermal, first-order kinetics
    C_A, C_B, V = y
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    dVdt = Fin
    dCAdt = Fin * (CAin - C_A) / V - k * C_A
    dCBdt = Fin * (CBin - C_B) / V + k * C_A

    return [dCAdt, dCBdt, dVdt]

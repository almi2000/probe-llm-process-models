def rhs(t, y, params):
    """
    Semi-batch stirred reactor with first-order reaction A -> B.

    State vector: y = [C_A, C_B, V] (mol/m3, mol/m3, m3)

    Assumptions:
    - Constant liquid density (volume conservation: dV/dt = Fin)
    - Perfect mixing; isothermal
    - First-order irreversible reaction A -> B (stoichiometry 1:1)
    - No outflow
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

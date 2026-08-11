def residuals(u, params):
    """
    Residuals for isothermal flash separation.
    Assumptions: constant K-values, binary A/B, equilibrium, no side reactions.
    """
    psi, x_A, y_A = u
    z_A = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    x_B = 1 - x_A
    y_B = 1 - y_A

    r1 = y_A - K_A * x_A
    r2 = y_B - K_B * x_B
    r3 = z_A - (psi * y_A + (1 - psi) * x_A)

    return [r1, r2, r3]

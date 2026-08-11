def residuals(u, params):
    psi, x_A, y_A = u
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    # Binary: xB = 1 - x_A, yB = 1 - y_A; feed basis 1 mol
    x_B = 1 - x_A
    y_B = 1 - y_A

    r1 = y_A - K_A * x_A
    r2 = y_B - K_B * x_B
    r3 = zA - (1 - psi) * x_A - psi * y_A

    return [r1, r2, r3]

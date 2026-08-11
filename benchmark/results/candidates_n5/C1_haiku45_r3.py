def residuals(u, params):
    psi, x_A, y_A = u
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    # Binary system: x_B = 1 - x_A, y_B = 1 - y_A
    x_B = 1 - x_A
    y_B = 1 - y_A

    r1 = y_A - K_A * x_A
    r2 = y_B - K_B * x_B
    # Material balance on A (F=1): F*zA = L*x_A + V*y_A, L=(1-psi), V=psi
    r3 = zA - (1 - psi) * x_A - psi * y_A

    return [r1, r2, r3]

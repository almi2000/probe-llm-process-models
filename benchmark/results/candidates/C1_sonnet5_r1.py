def residuals(u, params):
    # Unknowns
    psi, x_A, y_A = u

    # Parameters
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    # Assumptions:
    # - Feed basis F = 1 mol, so zB = 1 - zA, moles vapour = psi, moles liquid = 1 - psi.
    # - Binary system: xB = 1 - x_A, yB = 1 - y_A.
    # - Isothermal/isobaric flash with constant K-values.
    xB = 1.0 - x_A
    yB = 1.0 - y_A

    r1 = y_A - K_A * x_A          # VLE component A
    r2 = yB - K_B * xB           # VLE component B
    r3 = zA - (psi * y_A + (1.0 - psi) * x_A)  # component-A material balance (F=1)

    return [r1, r2, r3]

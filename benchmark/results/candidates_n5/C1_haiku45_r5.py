def residuals(u, params):
    """
    Residuals for isothermal binary flash drum.
    Unknowns: u = [psi, x_A, y_A]. Assumptions: binary, constant K, equilibrium, F=1 mol.
    """
    psi, x_A, y_A = u
    z_A = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    x_B = 1 - x_A
    y_B = 1 - y_A

    r1 = y_A - K_A * x_A                       # VLE for A
    r2 = y_B - K_B * x_B                       # VLE for B
    r3 = z_A - (psi * y_A + (1 - psi) * x_A)   # material balance for A

    return [r1, r2, r3]

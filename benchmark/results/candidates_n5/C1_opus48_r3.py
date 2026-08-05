def residuals(u, params):
    # Assumptions:
    # - Steady-state isothermal flash, feed basis F = 1 mol, so V = psi and L = 1 - psi.
    # - Constant K-values (ideal VLE): y_i = K_i * x_i for each component.
    # - Binary system: xB = 1 - x_A, yB = 1 - y_A (mole fractions sum to 1),
    #   so the B equilibrium relation is implied and need not be a separate residual.
    # - zA is the feed mole fraction of A; zB = 1 - zA.
    psi, x_A, y_A = u
    zA = params["zA"]
    K_A = params["K_A"]
    K_B = params["K_B"]

    # 1) VLE for component A: y_A = K_A * x_A
    r1 = y_A - K_A * x_A

    # 2) VLE for component B: (1 - y_A) = K_B * (1 - x_A)
    r2 = (1.0 - y_A) - K_B * (1.0 - x_A)

    # 3) Component A material balance: zA = (1 - psi) * x_A + psi * y_A
    r3 = zA - ((1.0 - psi) * x_A + psi * y_A)

    return [r1, r2, r3]

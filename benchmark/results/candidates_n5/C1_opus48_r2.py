def residuals(u, params):
    # Assumptions:
    # - Single feed basis F = 1 mol, so V = psi and L = 1 - psi.
    # - Constant K-values (ideal VLE): y_i = K_i * x_i for each component.
    # - Binary system: xB = 1 - x_A, yB = 1 - y_A (mole fractions sum to 1),
    #   so component B's balance/equilibrium are implied but we still need
    #   3 independent equations for the 3 unknowns [psi, x_A, y_A].
    # - Isothermal, steady state, streams leave in equilibrium.
    psi, x_A, y_A = u
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    # Equilibrium for A: y_A = K_A * x_A
    r1 = y_A - K_A * x_A

    # Equilibrium for B: (1 - y_A) = K_B * (1 - x_A)
    r2 = (1.0 - y_A) - K_B * (1.0 - x_A)

    # Component A material balance: zA = psi*y_A + (1-psi)*x_A
    r3 = zA - (psi * y_A + (1.0 - psi) * x_A)

    return [r1, r2, r3]

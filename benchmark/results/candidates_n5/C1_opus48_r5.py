def residuals(u, params):
    # Assumptions:
    # - Isothermal flash, single equilibrium stage: vapour and liquid leave in equilibrium.
    # - Constant K-values: y_i = K_i * x_i (ideal, T/P fixed).
    # - Binary system: only components A and B, so xB = 1 - x_A, yB = 1 - y_A.
    # - Feed basis F = 1 mol; psi = V/F is the vapour fraction, liquid fraction = 1 - psi.
    # - Total (overall) material balance is implied by the two component balances plus
    #   the summation constraints; here we use the A-balance plus the vapour equilibria
    #   for A and B, which together (with xB=1-xA, yB=1-yA) close the system.
    psi, x_A, y_A = u
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    # Complementary mole fractions (binary summation constraints built in)
    x_B = 1.0 - x_A
    y_B = 1.0 - y_A

    # Residual 1: equilibrium for component A -> y_A = K_A * x_A
    r1 = y_A - K_A * x_A

    # Residual 2: equilibrium for component B -> y_B = K_B * x_B
    r2 = y_B - K_B * x_B

    # Residual 3: component A material balance (F = 1):
    #   zA = (1 - psi) * x_A + psi * y_A
    r3 = zA - ((1.0 - psi) * x_A + psi * y_A)

    return [r1, r2, r3]

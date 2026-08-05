def residuals(u, params):
    psi, x_A, y_A = u
    zA = params["zA"]
    K_A = params["K_A"]
    K_B = params["K_B"]

    # Assumptions:
    # - Basis: F = 1 mol feed, so overall material balance is automatically
    #   satisfied via V = psi, L = 1 - psi.
    # - Binary system: xB = 1 - x_A, yB = 1 - y_A (component summation built in).
    # - Constant (composition-independent) K-values: y_i = K_i * x_i.
    # - Single equilibrium flash stage (V and L leave in equilibrium at drum T,P).

    xB = 1.0 - x_A
    yB = 1.0 - y_A

    # Residual 1: VLE for component A
    r1 = y_A - K_A * x_A

    # Residual 2: VLE for component B (equivalent to K_B*xB - yB = 0)
    r2 = yB - K_B * xB

    # Residual 3: Component A material balance
    # F*zA = V*y_A + L*x_A, with F=1, V=psi, L=1-psi
    r3 = zA - psi * y_A - (1.0 - psi) * x_A

    return [r1, r2, r3]

def residuals(u, params):
    psi, x_A, y_A = u
    zA = params["zA"]
    K_A = params["K_A"]
    K_B = params["K_B"]

    # Assumptions:
    # - Basis F = 1 mol total feed, so overall material balance F = V + L is
    #   automatically satisfied and only component balances are needed.
    # - xB = 1 - x_A, yB = 1 - y_A (binary system, mole fractions sum to 1).
    # - VLE is ideal/constant-K: y_i = K_i * x_i for each component.
    # - Equilibrium (flash) is isothermal/isobaric with constant K_A, K_B.
    # - psi = V/F is the vapour fraction (0 <= psi <= 1 at the true solution).

    xB = 1 - x_A
    yB = 1 - y_A

    # Component A material balance: zA = psi*y_A + (1-psi)*x_A
    r1 = psi * y_A + (1 - psi) * x_A - zA

    # VLE relation for component A: y_A = K_A * x_A
    r2 = y_A - K_A * x_A

    # VLE relation for component B (equivalently ensures overall consistency
    # since xB, yB are defined via x_A, y_A): yB = K_B * xB
    r3 = yB - K_B * xB

    return [r1, r2, r3]

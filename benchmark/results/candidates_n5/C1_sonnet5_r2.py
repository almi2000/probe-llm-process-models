def residuals(u, params):
    # Unknowns: u = [psi, x_A, y_A], where psi = V/F (vapour fraction)
    psi, x_A, y_A = u
    zA = params["zA"]
    K_A = params["K_A"]
    K_B = params["K_B"]

    xB = 1.0 - x_A
    yB = 1.0 - y_A

    # Assumptions:
    # 1) Basis F = 1 mol total feed, so L = 1 - psi, V = psi (component balances below use this).
    # 2) Constant (composition-independent) K-values as given: y_i = K_i * x_i.
    # 3) Equilibrium holds for both components; only one is independent given x_A, y_A,
    #    xB = 1 - x_A, yB = 1 - y_A, but both K-relations are enforced explicitly here.
    # 4) Overall and component mole balances reduce (via zA = psi*y_A + (1-psi)*x_A)
    #    to the classic Rachford-Rice-type residual for component A.

    r1 = y_A - K_A * x_A                     # VLE for component A
    r2 = yB - K_B * xB                       # VLE for component B (equivalent to VLE for B)
    r3 = zA - (psi * y_A + (1.0 - psi) * x_A)  # component A material balance

    return [r1, r2, r3]

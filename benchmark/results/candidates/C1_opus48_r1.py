def residuals(u, params):
    # Isothermal flash of a binary A/B feed, basis F = 1 mol.
    # Unknowns: u = [psi, x_A, y_A] with psi = V/F.
    # Assumptions:
    #   - Constant K-values (given): y_i = K_i * x_i for each component.
    #   - Steady state, ideal equilibrium stage.
    #   - Binary: xB = 1 - x_A, yB = 1 - y_A.
    #   - Feed basis F = 1 mol, so V = psi and L = 1 - psi.
    psi, x_A, y_A = u
    zA = params["zA"]
    K_A = params["K_A"]
    K_B = params["K_B"]

    x_B = 1.0 - x_A
    y_B = 1.0 - y_A

    r1 = y_A - K_A * x_A                        # equilibrium component A
    r2 = y_B - K_B * x_B                        # equilibrium component B
    r3 = zA - ((1.0 - psi) * x_A + psi * y_A)   # component-A material balance (F=1)

    return [r1, r2, r3]

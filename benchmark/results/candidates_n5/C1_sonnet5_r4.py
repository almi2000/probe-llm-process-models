def residuals(u, params):
    psi, x_A, y_A = u
    zA = params["zA"]
    K_A = params["K_A"]
    K_B = params["K_B"]

    # Assumptions:
    # - F = 1 mol total feed (basis), isothermal flash, VLE constant K-values.
    # - xB = 1 - x_A, yB = 1 - y_A (binary system, no inerts).
    # - Overall mass balance F = V + L already reduces to psi = V/F implicitly
    #   via the component balances below (F=1).
    # - Equilibrium relation y_i = K_i * x_i applies to both components.

    r1 = y_A - K_A * x_A                                  # VLE for A
    r2 = (1 - y_A) - K_B * (1 - x_A)                       # VLE for B
    r3 = zA - (psi * y_A + (1 - psi) * x_A)                # component A material balance

    return [r1, r2, r3]

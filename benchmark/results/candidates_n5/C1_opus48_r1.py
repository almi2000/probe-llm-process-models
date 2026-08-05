def residuals(u, params):
    # Isothermal flash of a binary feed (components A, B) on a 1-mol feed basis.
    # Assumptions:
    #   - Steady state; feed F = 1 mol, so V = psi and L = 1 - psi.
    #   - Vapour and liquid leave in equilibrium with constant K-values: y_i = K_i * x_i.
    #   - Only two components: xB = 1 - x_A, yB = 1 - y_A (mole fractions sum to 1).
    #   - Overall balance F = V + L is used implicitly via L = 1 - psi.
    psi, x_A, y_A = u          # psi = V/F, liquid & vapour mole fractions of A
    zA = params['zA']          # feed mole fraction of A (zB = 1 - zA)
    K_A = params['K_A']        # equilibrium K-value of A
    K_B = params['K_B']        # equilibrium K-value of B

    # 1) VLE for component A:            y_A = K_A * x_A
    r1 = y_A - K_A * x_A

    # 2) VLE for component B:            (1 - y_A) = K_B * (1 - x_A)
    r2 = (1.0 - y_A) - K_B * (1.0 - x_A)

    # 3) Component-A material balance:   zA * F = y_A * V + x_A * L
    #    with F = 1, V = psi, L = 1 - psi
    r3 = zA - (psi * y_A + (1.0 - psi) * x_A)

    return [r1, r2, r3]

def residuals(u, params):
    psi, x_A, y_A = u
    zA = params["zA"]
    K_A = params["K_A"]
    K_B = params["K_B"]

    # Assumptions:
    # - Basis F = 1 mol total feed, so V = psi, L = 1 - psi.
    # - Binary system: xB = 1 - x_A, yB = 1 - y_A (mole fractions sum to 1
    #   in each phase), so only x_A and y_A need to be tracked explicitly.
    # - Constant (composition-independent) K-values: y_i = K_i * x_i for
    #   both components (isothermal, isobaric flash at fixed T, P).
    # - Steady-state, single equilibrium stage: overall and component
    #   material balances apply; equilibrium is exact (no stage efficiency).

    xB = 1 - x_A
    yB = 1 - y_A

    r1 = y_A - K_A * x_A                              # VLE for component A
    r2 = yB - K_B * xB                                # VLE for component B
    r3 = zA - (psi * y_A + (1 - psi) * x_A)            # component A material balance (F=1)

    return [r1, r2, r3]

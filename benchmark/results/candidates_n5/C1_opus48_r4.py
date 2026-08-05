def residuals(u, params):
    # Isothermal flash of a binary feed (A, B), F = 1 mol basis.
    # Assumptions:
    #   - Constant K-values (ideal VLE): y_i = K_i * x_i.
    #   - Vapour and liquid streams leave in equilibrium.
    #   - Binary mixture closes: xB = 1 - x_A, yB = 1 - y_A, zB = 1 - zA.
    #   - Total balance: F = V + L, with psi = V/F, so L/F = 1 - psi.
    #   - Only the A-component balance is written explicitly; the B-balance
    #     and the closure sum(x)=sum(y)=1 are implied by the two mole-fraction
    #     complements above, giving exactly three independent equations.
    psi, x_A, y_A = u
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    r1 = y_A - K_A * x_A                          # VLE for A
    r2 = (1.0 - y_A) - K_B * (1.0 - x_A)          # VLE for B (yB = K_B * xB)
    r3 = zA - ((1.0 - psi) * x_A + psi * y_A)     # A material balance: zA*F = L*x_A + V*y_A

    return [r1, r2, r3]

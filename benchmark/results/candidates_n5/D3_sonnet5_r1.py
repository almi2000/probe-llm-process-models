def residuals(u, params):
    # u = [psi, x_A, y_A], psi = V/F (vapor fraction on 1-mol feed basis)
    #
    # Assumptions:
    # - Ideal vapor phase (fugacity coefficients = 1), so K_i = gamma_i*Psat_i/P
    #   (modified Raoult's law) is applicable as given.
    # - Isothermal/isobaric operation: T and P are fixed and consistent with the
    #   supplied Psat_A, Psat_B (already evaluated at the flash temperature) and
    #   with tau_AB, tau_BA, alpha (NRTL parameters assumed T-independent here).
    # - Feed, vapor and liquid are all binary (A+B only), F = 1 mol total feed.
    # - Single vapor-liquid equilibrium stage (no entrainment, instantaneous
    #   equilibrium between the two exiting streams).
    # - x_A, x_B, y_A, y_B are physically in [0,1]; this is enforced by the
    #   solver's initial guess / bounds, not inside the residuals themselves.

    psi, x_A, y_A = u

    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']

    x_B = 1.0 - x_A
    y_B = 1.0 - y_A

    G_AB = math.exp(-alpha * tau_AB)
    G_BA = math.exp(-alpha * tau_BA)

    ln_gamma_A = x_B**2 * (
        tau_BA * (G_BA / (x_A + x_B * G_BA))**2
        + tau_AB * G_AB / (x_B + x_A * G_AB)**2
    )
    ln_gamma_B = x_A**2 * (
        tau_AB * (G_AB / (x_B + x_A * G_AB))**2
        + tau_BA * G_BA / (x_A + x_B * G_BA)**2
    )

    gamma_A = math.exp(ln_gamma_A)
    gamma_B = math.exp(ln_gamma_B)

    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P

    r1 = y_A - K_A * x_A                     # VLE relation for A
    r2 = y_B - K_B * x_B                     # VLE relation for B
    r3 = zA - psi * y_A - (1.0 - psi) * x_A  # component-A material balance

    return [r1, r2, r3]

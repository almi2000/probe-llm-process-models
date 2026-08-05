def residuals(u, params):
    from math import exp

    # Assumptions:
    # - Isothermal, isobaric flash on a 1-mol feed basis (F = 1), so V = psi and L = 1 - psi.
    # - Modified Raoult's law: K_i = gamma_i * Psat_i / P, with gamma_i from binary NRTL.
    # - NRTL is symmetric in G_AB = exp(-alpha*tau_AB), G_BA = exp(-alpha*tau_BA).
    # - Equilibrium written as y_i = K_i * x_i for both components (this pair of
    #   equilibrium relations also enforces the summation constraints on x and y,
    #   so an explicit sum equation is not needed).
    # - Third residual is the component-A overall material balance.
    # - gamma depends on the LIQUID composition x_A (x_B = 1 - x_A).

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

    # NRTL activity coefficients (liquid phase)
    G_AB = exp(-alpha * tau_AB)
    G_BA = exp(-alpha * tau_BA)

    ln_gamma_A = x_B**2 * (
        tau_BA * (G_BA / (x_A + x_B * G_BA))**2
        + tau_AB * G_AB / (x_B + x_A * G_AB)**2
    )
    ln_gamma_B = x_A**2 * (
        tau_AB * (G_AB / (x_B + x_A * G_AB))**2
        + tau_BA * G_BA / (x_A + x_B * G_BA)**2
    )

    gamma_A = exp(ln_gamma_A)
    gamma_B = exp(ln_gamma_B)

    # K-values via modified Raoult's law
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P

    # Residuals
    r1 = y_A - K_A * x_A          # equilibrium, component A
    r2 = y_B - K_B * x_B          # equilibrium, component B
    r3 = zA - (psi * y_A + (1.0 - psi) * x_A)  # component-A material balance

    return [r1, r2, r3]

def residuals(u, params):
    from math import exp
    # Unpack unknowns: psi = V/F (vapour fraction), liquid & vapour mole fractions of A
    psi, x_A, y_A = u
    # Read parameters
    zA     = params['zA']       # feed mole fraction of A
    Psat_A = params['Psat_A']   # pure-component saturation pressure of A
    Psat_B = params['Psat_B']   # pure-component saturation pressure of B
    P      = params['P']        # drum pressure
    tau_AB = params['tau_AB']   # NRTL binary interaction parameter A-B
    tau_BA = params['tau_BA']   # NRTL binary interaction parameter B-A
    alpha  = params['alpha']    # NRTL non-randomness parameter

    # Assumptions:
    #  - Binary mixture: x_B = 1 - x_A, y_B = 1 - y_A (mole fractions sum to 1).
    #  - Modified Raoult's law: K_i = gamma_i * Psat_i / P, so y_i = K_i * x_i.
    #  - Vapour phase is ideal (gamma applied only to the liquid via NRTL).
    #  - Isothermal, isobaric drum; Psat_i and tau/alpha are constants in params.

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

    # Residual 1: equilibrium for A, y_A = K_A * x_A
    r1 = y_A - K_A * x_A
    # Residual 2: equilibrium for B, y_B = K_B * x_B
    r2 = y_B - K_B * x_B
    # Residual 3: component-A material balance, zA = psi*y_A + (1-psi)*x_A
    r3 = zA - (psi * y_A + (1.0 - psi) * x_A)

    return [r1, r2, r3]

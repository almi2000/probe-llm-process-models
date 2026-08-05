def residuals(u, params):
    # u = [psi, x_A, y_A]; psi = V/F (vapour fraction), F = 1 mol feed basis
    psi, x_A, y_A = u

    # Read parameters
    zA     = params['zA']       # feed mole fraction of A
    Psat_A = params['Psat_A']   # pure-component saturation pressure of A
    Psat_B = params['Psat_B']   # pure-component saturation pressure of B
    P      = params['P']        # drum pressure
    tau_AB = params['tau_AB']   # NRTL binary interaction parameter A-B
    tau_BA = params['tau_BA']   # NRTL binary interaction parameter B-A
    alpha  = params['alpha']    # NRTL non-randomness parameter

    # Complementary mole fractions (binary system)
    x_B = 1.0 - x_A
    y_B = 1.0 - y_A

    # Import math (self-contained assumption: no external globals guaranteed)
    from math import exp

    # NRTL G parameters
    G_AB = exp(-alpha * tau_AB)
    G_BA = exp(-alpha * tau_BA)

    # NRTL liquid-phase activity coefficients (composition from LIQUID phase x_A, x_B)
    ln_gamma_A = x_B**2 * (tau_BA * (G_BA / (x_A + x_B * G_BA))**2
                           + tau_AB * G_AB / (x_B + x_A * G_AB)**2)
    ln_gamma_B = x_A**2 * (tau_AB * (G_AB / (x_B + x_A * G_AB))**2
                           + tau_BA * G_BA / (x_A + x_B * G_BA)**2)
    gamma_A = exp(ln_gamma_A)
    gamma_B = exp(ln_gamma_B)

    # Modified Raoult's law K-values
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P

    # Residuals:
    # 1) Equilibrium for A: y_A = K_A * x_A
    r1 = y_A - K_A * x_A
    # 2) Equilibrium for B: y_B = K_B * x_B  (written with complementary fractions)
    r2 = y_B - K_B * x_B
    # 3) Component-A material balance: zA = psi*y_A + (1-psi)*x_A
    r3 = zA - (psi * y_A + (1.0 - psi) * x_A)

    return [r1, r2, r3]

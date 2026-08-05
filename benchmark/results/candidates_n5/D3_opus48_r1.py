def residuals(u, params):
    import math
    # Unknowns: psi = V/F (vapour fraction), liquid mole fraction x_A, vapour mole fraction y_A
    psi, x_A, y_A = u

    # Parameters
    zA     = params['zA']       # feed mole fraction of A
    Psat_A = params['Psat_A']   # pure-component saturation pressure of A
    Psat_B = params['Psat_B']   # pure-component saturation pressure of B
    P      = params['P']        # drum pressure
    tau_AB = params['tau_AB']   # NRTL binary interaction parameter
    tau_BA = params['tau_BA']   # NRTL binary interaction parameter
    alpha  = params['alpha']    # NRTL non-randomness parameter

    # Complements (binary system): x_B = 1 - x_A, y_B = 1 - y_A
    x_B = 1.0 - x_A
    y_B = 1.0 - y_A

    # NRTL model
    G_AB = math.exp(-alpha * tau_AB)
    G_BA = math.exp(-alpha * tau_BA)

    ln_gamma_A = x_B**2 * (tau_BA * (G_BA / (x_A + x_B * G_BA))**2
                           + tau_AB * G_AB / (x_B + x_A * G_AB)**2)
    ln_gamma_B = x_A**2 * (tau_AB * (G_AB / (x_B + x_A * G_AB))**2
                           + tau_BA * G_BA / (x_A + x_B * G_BA)**2)

    gamma_A = math.exp(ln_gamma_A)
    gamma_B = math.exp(ln_gamma_B)

    # Modified Raoult's law K-values
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P

    # Assumptions:
    #  - Isothermal, isobaric drum; vapour and liquid leave in equilibrium.
    #  - Ideal vapour phase (no fugacity/Poynting corrections): y_i = K_i * x_i.
    #  - Feed basis F = 1 mol, so psi = V/F is the vapour flow and (1-psi) the liquid flow.
    #  - Component B mole fractions are the binary complements of A.

    # Residual 1: equilibrium for A,  y_A = K_A * x_A
    r1 = y_A - K_A * x_A
    # Residual 2: equilibrium for B,  y_B = K_B * x_B
    r2 = y_B - K_B * x_B
    # Residual 3: component-A material balance,  zA = psi*y_A + (1-psi)*x_A
    r3 = zA - (psi * y_A + (1.0 - psi) * x_A)

    return [r1, r2, r3]

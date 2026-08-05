def residuals(u, params):
    psi, x_A, y_A = u
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']
    
    # Assumption: Temperature is constant (isothermal) and pressure is constant (isobaric)
    # Assumption: Feed is 1 mol basis, so F = 1
    # Assumption: Vapour and liquid phases are in equilibrium, and K-values are defined by modified Raoult's law
    # Assumption: Liquid-phase activity coefficients are computed via NRTL model as given
    
    x_B = 1 - x_A
    y_B = 1 - y_A
    
    # Compute G_AB and G_BA
    G_AB = np.exp(-alpha * tau_AB)
    G_BA = np.exp(-alpha * tau_BA)
    
    # Compute gamma_A and gamma_B using NRTL equations
    def gamma_i(x_A, x_B, tau_AB, tau_BA, G_AB, G_BA, alpha):
        # Ensure x_A and x_B are positive and sum to 1
        if x_A <= 0 or x_B <= 0:
            return np.nan
        # Compute gamma_A
        if x_A == 0:
            gamma_A = 1.0
        else:
            term1 = tau_BA * (G_BA / (x_A + x_B * G_BA))**2
            term2 = tau_AB * G_AB / (x_B + x_A * G_AB)**2
            ln_gamma_A = x_B**2 * (term1 + term2)
            gamma_A = np.exp(ln_gamma_A)
        # Compute gamma_B
        if x_B == 0:
            gamma_B = 1.0
        else:
            term1 = tau_AB * (G_AB / (x_B + x_A * G_AB))**2
            term2 = tau_BA * G_BA / (x_A + x_B * G_BA)**2
            ln_gamma_B = x_A**2 * (term1 + term2)
            gamma_B = np.exp(ln_gamma_B)
        return gamma_A, gamma_B
    
    gamma_A, gamma_B = gamma_i(x_A, x_B, tau_AB, tau_BA, G_AB, G_BA, alpha)
    
    # Compute K-values
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P
    
    # Residual 1: Component A material balance
    # F*zA = V*yA + L*x_A
    # Since F = 1, V = psi, L = 1 - psi
    R1 = psi * y_A + (1 - psi) * x_A - zA
    
    # Residual 2: Vapour-phase equilibrium for component A
    R2 = y_A - K_A * x_A
    
    # Residual 3: Vapour-phase equilibrium for component B
    R3 = y_B - K_B * x_B
    
    return [R1, R2, R3]
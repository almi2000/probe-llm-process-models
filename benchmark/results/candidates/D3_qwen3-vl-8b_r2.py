def residuals(u, params):
    psi, x_A, y_A = u
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']
    
    # Assumption: Feed is 1 mol basis, so F = 1, V = psi, L = 1 - psi
    x_B = 1 - x_A
    y_B = 1 - y_A
    
    # Compute G_AB and G_BA
    G_AB = exp(-alpha * tau_AB)
    G_BA = exp(-alpha * tau_BA)
    
    # Compute gamma_A and gamma_B using NRTL model
    def gamma_i(x_A, x_B, tau_AB, tau_BA, G_AB, G_BA):
        # Ensure x_A and x_B are positive to avoid division by zero
        if x_A <= 0 or x_B <= 0:
            return float('inf')  # Avoid division by zero; this will not be the solution
        # Compute gamma_A
        if i == 'A':
            term1 = tau_BA * (G_BA / (x_A + x_B * G_BA))**2
            term2 = tau_AB * G_AB / (x_B + x_A * G_AB)**2
            ln_gamma_A = x_B**2 * (term1 + term2)
            gamma_A = exp(ln_gamma_A)
        else:  # i == 'B'
            term1 = tau_AB * (G_AB / (x_B + x_A * G_AB))**2
            term2 = tau_BA * G_BA / (x_A + x_B * G_BA)**2
            ln_gamma_B = x_A**2 * (term1 + term2)
            gamma_B = exp(ln_gamma_B)
        return gamma_A if i == 'A' else gamma_B
    
    # Compute K_A and K_B using modified Raoult's law
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P
    
    # Residual 1: Component A material balance
    # zA = psi * y_A + (1 - psi) * x_A
    R1 = psi * y_A + (1 - psi) * x_A - zA
    
    # Residual 2: Component B material balance (equivalent to R1 since sum=1)
    # zB = psi * y_B + (1 - psi) * x_B
    # But since y_B = 1 - y_A and x_B = 1 - x_A, we can use:
    R2 = psi * (1 - y_A) + (1 - psi) * (1 - x_A) - (1 - zA)
    
    # Residual 3: Vapour-liquid equilibrium for component A: y_A = K_A * x_A
    R3 = y_A - K_A * x_A
    
    # Return residuals
    return [R1, R2, R3]
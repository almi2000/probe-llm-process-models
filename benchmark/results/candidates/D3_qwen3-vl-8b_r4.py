def residuals(u, params):
    psi, x_A, y_A = u
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']
    
    # Assumption: Feed is 1 mol basis, and V + L = 1, so x_B = 1 - x_A, y_B = 1 - y_A
    x_B = 1 - x_A
    y_B = 1 - y_A
    
    # Compute activity coefficients using NRTL model
    G_AB = np.exp(-alpha * tau_AB)
    G_BA = np.exp(-alpha * tau_BA)
    
    # Compute gamma_A and gamma_B
    def ln_gamma_A(x_A, x_B, G_AB, G_BA, tau_AB, tau_BA):
        term1 = tau_BA * (G_BA / (x_A + x_B * G_BA))**2
        term2 = tau_AB * G_AB / (x_B + x_A * G_AB)**2
        return x_B**2 * (term1 + term2)
    
    def ln_gamma_B(x_A, x_B, G_AB, G_BA, tau_AB, tau_BA):
        term1 = tau_AB * (G_AB / (x_B + x_A * G_AB))**2
        term2 = tau_BA * G_BA / (x_A + x_B * G_BA)**2
        return x_A**2 * (term1 + term2)
    
    gamma_A = np.exp(ln_gamma_A(x_A, x_B, G_AB, G_BA, tau_AB, tau_BA))
    gamma_B = np.exp(ln_gamma_B(x_A, x_B, G_AB, G_BA, tau_AB, tau_BA))
    
    # Compute K-values using modified Raoult's law
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P
    
    # Equilibrium relations: y_i = K_i * x_i
    residual1 = y_A - K_A * x_A  # Component A equilibrium
    residual2 = y_B - K_B * x_B  # Component B equilibrium
    
    # Component A material balance: F*zA = V*yA + L*xA
    residual3 = zA - psi * y_A - (1 - psi) * x_A  # Material balance for A
    
    return [residual1, residual2, residual3]
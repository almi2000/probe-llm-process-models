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
    
    # Compute activity coefficients using NRTL equations
    def ln_gamma_A(xA, xB, tau_AB, tau_BA, G_AB, G_BA):
        return xB**2 * ( tau_BA * (G_BA / (xA + xB * G_BA))**2 + tau_AB * G_AB / (xB + xA * G_AB)**2 )
    
    def ln_gamma_B(xA, xB, tau_AB, tau_BA, G_AB, G_BA):
        return xA**2 * ( tau_AB * (G_AB / (xB + xA * G_AB))**2 + tau_BA * G_BA / (xA + xB * G_BA)**2 )
    
    # Compute gamma_A and gamma_B
    ln_gamma_A_val = ln_gamma_A(x_A, x_B, tau_AB, tau_BA, G_AB, G_BA)
    ln_gamma_B_val = ln_gamma_B(x_A, x_B, tau_AB, tau_BA, G_AB, G_BA)
    gamma_A = exp(ln_gamma_A_val)
    gamma_B = exp(ln_gamma_B_val)
    
    # Compute K-values using modified Raoult's law
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P
    
    # Residual 1: Component A material balance
    # V*y_A + L*x_A = F*z_A
    # => psi*y_A + (1 - psi)*x_A = zA
    R1 = psi * y_A + (1 - psi) * x_A - zA
    
    # Residual 2: Vapour-phase equilibrium for A
    # y_A = K_A * x_A
    R2 = y_A - K_A * x_A
    
    # Residual 3: Vapour-phase equilibrium for B
    # y_B = K_B * x_B
    R3 = y_B - K_B * x_B
    
    return [R1, R2, R3]
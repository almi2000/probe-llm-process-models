def residuals(u, params):
    psi, x_A, y_A = u
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']
    
    # Assumption: Feed is 1 mol basis, and V + L = 1 mol total.
    x_B = 1 - x_A
    y_B = 1 - y_A
    
    # Compute G_AB and G_BA
    G_AB = exp(-alpha * tau_AB)
    G_BA = exp(-alpha * tau_BA)
    
    # Compute activity coefficients using NRTL
    ln_gamma_A = x_B**2 * ( tau_BA * (G_BA / (x_A + x_B * G_BA))**2 + tau_AB * G_AB / (x_B + x_A * G_AB)**2 )
    ln_gamma_B = x_A**2 * ( tau_AB * (G_AB / (x_B + x_A * G_AB))**2 + tau_BA * G_BA / (x_A + x_B * G_BA)**2 )
    gamma_A = exp(ln_gamma_A)
    gamma_B = exp(ln_gamma_B)
    
    # Compute K-values
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P
    
    # Residual 1: Component A material balance
    # zA = psi * y_A + (1 - psi) * x_A
    residual1 = psi * y_A + (1 - psi) * x_A - zA
    
    # Residual 2: Component B material balance (not needed if A is balanced, but for completeness)
    # zB = psi * y_B + (1 - psi) * x_B
    residual2 = psi * y_B + (1 - psi) * x_B - (1 - zA)
    
    # Residual 3: Vapour-phase equilibrium for component A
    residual3 = y_A - K_A * x_A
    
    return [residual1, residual2, residual3]
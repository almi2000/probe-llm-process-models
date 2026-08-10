def residuals(u, params):
    """
    Calculate residuals for isothermal, isobaric flash drum with NRTL VLE model.
    
    Assumptions:
    - Isothermal operation (T constant)
    - Isobaric operation (P constant)
    - Binary mixture only (components A and B)
    - Equilibrium between vapor and liquid phases
    - Modified Raoult's law applies with NRTL activity coefficients
    
    Args:
        u = [psi, x_A, y_A]: unknowns where psi=V/F, x_A=liquid mole fraction of A, y_A=vapor mole fraction of A
        params = dict containing: zA, Psat_A, Psat_B, P, tau_AB, tau_BA, alpha
    
    Returns:
        List of 3 residuals (each should be zero at solution)
    """
    psi, x_A, y_A = u
    
    # Extract parameters
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']
    
    # Calculate mole fractions of B
    x_B = 1.0 - x_A
    y_B = 1.0 - y_A
    
    # Calculate G terms for NRTL model
    G_AB = (-alpha * tau_AB) ** (1.0 / alpha) if alpha != 0 else 1.0
    G_BA = (-alpha * tau_BA) ** (1.0 / alpha) if alpha != 0 else 1.0
    
    # Calculate activity coefficients using NRTL model
    ln_gamma_A = x_B**2 * (tau_BA*(G_BA/(x_A + x_B*G_BA))**2 + tau_AB*G_AB/(x_B + x_A*G_AB)**2)
    ln_gamma_B = x_A**2 * (tau_AB*(G_AB/(x_B + x_A*G_AB))**2 + tau_BA*G_BA/(x_A + x_B*G_BA)**2)
    
    gamma_A = exp(ln_gamma_A) if ln_gamma_A else 1.0
    gamma_B = exp(ln_gamma_B) if ln_gamma_B else 1.0
    
    # Calculate K-values using modified Raoult's law
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P
    
    # Residual 1: Component A material balance (zA = y_A*psi + x_A*(1-psi))
    R1 = zA - (y_A * psi + x_A * (1.0 - psi))
    
    # Residual 2: Equilibrium relation for component A (K_A*x_A = y_A)
    R2 = K_A * x_A - y_A
    
    # Residual 3: Equilibrium relation for component B (K_B*x_B = y_B)
    R3 = K_B * x_B - y_B
    
    return [R1, R2, R3]
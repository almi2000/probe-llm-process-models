def residuals(u, params):
    """
    Calculate residuals for isothermal, isobaric flash drum separation.
    
    Assumptions:
    - Isothermal, isobaric conditions (T and P constant)
    - Ideal vapor phase behavior (modified Raoult's law applies)
    - Binary mixture with components A and B
    - NRTL activity coefficient model for non-ideal liquid phase
    
    Args:
        u = [psi, x_A, y_A] where:
            psi = V/F (vapor fraction)
            x_A = liquid mole fraction of A
            y_A = vapor mole fraction of A
        params = dict with keys: zA, Psat_A, Psat_B, P, tau_AB, tau_BA, alpha
    
    Returns:
        list of 3 residuals (zero at solution)
    """
    import math
    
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
    
    G_AB = math.exp(-alpha * tau_AB)
    G_BA = math.exp(-alpha * tau_BA)
    
    ln_gamma_A = (x_B**2) * (tau_BA * (G_BA / (x_A + x_B * G_BA))**2 + 
                             tau_AB * G_AB / (x_B + x_A * G_AB)**2)
    gamma_A = math.exp(ln_gamma_A)
    
    ln_gamma_B = (x_A**2) * (tau_AB * (G_AB / (x_B + x_A * G_AB))**2 + 
                             tau_BA * G_BA / (x_A + x_B * G_BA)**2)
    gamma_B = math.exp(ln_gamma_B)
    
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P
    
    residual_eqn1 = y_A - K_A * x_A
    residual_eqn2 = y_B - K_B * x_B
    residual_mass = zA - (psi * y_A + (1.0 - psi) * x_A)
    
    return [residual_eqn1, residual_eqn2, residual_mass]
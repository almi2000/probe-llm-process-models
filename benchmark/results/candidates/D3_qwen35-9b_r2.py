import math

def residuals(u, params):
    """
    Calculate residuals for isothermal, isobaric flash drum separation.
    
    Assumptions:
    - Isothermal, isobaric conditions (T and P constant)
    - Binary mixture (components A and B only)
    - Modified Raoult's law with ideal vapor phase behavior
    - NRTL model for liquid-phase non-ideality
    - No chemical reactions or heat effects
    """
    psi, x_A, y_A = u
    
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']
    
    x_B = 1 - x_A
    y_B = 1 - y_A
    
    G_AB = math.exp(-alpha * tau_AB)
    G_BA = math.exp(-alpha * tau_BA)
    
    ln_gamma_A = x_B**2 * (tau_BA*(G_BA/(x_A + x_B*G_BA))**2 + tau_AB*G_AB/(x_B + x_A*G_AB)**2)
    gamma_A = math.exp(ln_gamma_A)
    
    ln_gamma_B = x_A**2 * (tau_AB*(G_AB/(x_B + x_A*G_AB))**2 + tau_BA*G_BA/(x_A + x_B*G_BA)**2)
    gamma_B = math.exp(ln_gamma_B)
    
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P
    
    r1 = zA - psi*y_A - (1-psi)*x_A  # Component A overall material balance
    r2 = y_A - K_A*x_A                # VLE relation for component A
    r3 = y_B - K_B*x_B                # VLE relation for component B
    
    return [r1, r2, r3]
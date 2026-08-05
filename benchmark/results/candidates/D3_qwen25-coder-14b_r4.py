import numpy as np

def residuals(u, params):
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
    
    G_AB = np.exp(-alpha * tau_AB)
    G_BA = np.exp(-alpha * tau_BA)
    
    ln_gamma_A = x_B**2 * (tau_BA * (G_BA / (x_A + x_B * G_BA))**2 + tau_AB * G_AB / (x_B + x_A * G_AB)**2)
    ln_gamma_B = x_A**2 * (tau_AB * (G_AB / (x_B + x_A * G_AB))**2 + tau_BA * G_BA / (x_A + x_B * G_BA)**2)
    
    gamma_A = np.exp(ln_gamma_A)
    gamma_B = np.exp(ln_gamma_B)
    
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P
    
    # Equilibrium relation for component A
    residual1 = y_A - psi * x_A / (zA * K_A + (1 - zA) * K_B)
    
    # Equilibrium relation for component B
    residual2 = y_B - psi * x_B / ((1 - zA) * K_A + zA * K_B)
    
    # Material balance for component A
    residual3 = zA - (x_A + psi * y_A)
    
    return [residual1, residual2, residual3]
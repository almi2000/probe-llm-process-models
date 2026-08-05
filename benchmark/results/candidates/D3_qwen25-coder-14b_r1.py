import numpy as np

def residuals(u, params):
    psi, x_A, y_A = u  # Unpack variables
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']
    
    x_B = 1 - x_A
    y_B = 1 - y_A
    
    # Calculate activity coefficients using NRTL model
    G_AB = np.exp(-alpha * tau_AB)
    G_BA = np.exp(-alpha * tau_BA)
    
    ln_gamma_A = x_B**2 * (tau_BA * (G_BA / (x_A + x_B * G_BA))**2 + 
                          tau_AB * G_AB / (x_B + x_A * G_AB)**2)
    ln_gamma_B = x_A**2 * (tau_AB * (G_AB / (x_B + x_A * G_AB))**2 + 
                          tau_BA * G_BA / (x_A + x_B * G_BA)**2)
    
    gamma_A = np.exp(ln_gamma_A)
    gamma_B = np.exp(ln_gamma_B)
    
    # Calculate K-values
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P
    
    # Equilibrium relations (K_i = y_i / x_i)
    res1 = y_A - x_A * K_A  # Residual for component A
    res2 = y_B - x_B * K_B  # Residual for component B
    
    # Material balance equation
    res3 = psi * zA - (x_A + y_A)  # Component A material balance
    
    return [res1, res2, res3]
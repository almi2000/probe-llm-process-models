import math

def residuals(u, params):
    # Extract parameters from input dictionary
    zA, Psat_A, Psat_B, P, tau_AB, tau_BA, alpha = params['zA'], params['Psat_A'], params['Psat_B'], params['P'], params['tau_AB'], params['tau_BA'], params['alpha']
    
    # Define the vapour and liquid phases
    x_A, y_A = u[1], u[2]
    
    # Calculate K values using modified Raoult's law
    gamma_A = math.exp(tau_AB * (G_AB / (x_A + x_B * G_BA))**2) / (x_A + x_B * G_BA)
    gamma_B = math.exp(tau_BA * (G_BA / (x_B + x_A * G_AB))**2) / (x_B + x_A * G_AB)
    
    # Calculate vapour and liquid phases
    psi = y_A / (y_A + y_B)
    y_B = 1 - psi
    
    # Define the residual functions
    def resid_psi(u, params):
        return u[0] - psi
    
    def resid_xA(u, params):
        K_A = gamma_A * Psat_A / P
        x_A_eqn = (K_A * y_A) / ((1 + K_A) * (y_A + y_B)) - x_A  # Material balance for A
        return x_A_eqn
    
    def resid_yA(u, params):
        K_B = gamma_B * Psat_B / P
        y_A_eqn = (K_B * y_B) / ((1 + K_B) * (y_A + y_B)) - y_A  # Material balance for B
        return y_A_eqn
    
    # Calculate residuals
    resid_u = [resid_psi(u, params), resid_xA(u, params), resid_yA(u, params)]
    
    return resid_u
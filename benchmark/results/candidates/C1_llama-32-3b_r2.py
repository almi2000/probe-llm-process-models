import numpy as np

def residuals(u, params):
    # Unpack input parameters
    zA, K_A, K_B = params['zA'], params['K_A'], params['K_B']
    
    # Unpack unknown vector u
    psi, x_A, y_A = u
    
    # Assume the vapour and liquid streams are separated at a point where the total volume is F (i.e., no accumulation)
    # This means that V = psi * F, which implies psi = V/F
    
    # Calculate residuals for vapour-liquid equilibrium
    resid_K_A = K_A - y_A / x_A  # Residual for K_A
    resid_K_B = K_B - (1 - y_A) / (1 - x_A)  # Residual for K_B (using xB = 1 - x_A)
    
    # Calculate residual for component balance on A
    resid_compA = zA - psi * y_A + x_A  # Residual for component balance on A
    
    return [resid_K_A, resid_K_B, resid_compA]
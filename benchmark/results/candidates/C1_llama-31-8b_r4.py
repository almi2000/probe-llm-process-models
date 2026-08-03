def residuals(u, params):
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    psi, x_A, y_A = u  # vapour fraction and mole fractions of A in liquid and vapour phases
    
    # Component material balance: sum of mole fractions equals 1
    residual_1 = zA - (x_A + (psi / (1 + psi)) * (y_A - x_A))
    
    # Vapour-liquid equilibrium for component A: y_A = K_A * x_A
    residual_2 = y_A - K_A * x_A
    
    # Vapour-liquid equilibrium for component B: y_B = K_B * x_B, with x_B = 1 - x_A and y_B = 1 - y_A
    residual_3 = (1 - y_A) - K_B * (1 - x_A)
    
    return [residual_1, residual_2, residual_3]
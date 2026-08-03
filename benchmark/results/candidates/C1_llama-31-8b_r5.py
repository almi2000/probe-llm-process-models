def residuals(u, params):
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    psi, x_A, y_A = u  # vapour fraction and mole fractions of A in liquid and vapour phases
    
    # assumption: no phase equilibrium errors (y_i = K_i * x_i)
    residual_1 = (psi / (1 - psi)) * (y_A / x_A) - K_A  # material balance for component A
    residual_2 = (psi / (1 - psi)) * ((1 - y_A) / (1 - x_A)) - K_B  # material balance for component B
    residual_3 = zA - x_A  # component material balance in liquid phase

    return [residual_1, residual_2, residual_3]
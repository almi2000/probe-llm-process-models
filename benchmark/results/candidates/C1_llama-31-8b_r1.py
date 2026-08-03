def residuals(u, params):
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    # Assume u is a vector of three elements: psi, x_A, y_A
    psi, x_A, y_A = u

    # Component material balance for A and B (assuming no accumulation)
    residual_zA = zA - x_A  # assumption: feed basis is 1 mol
    residual_zB = 1 - zA - (1 - x_A)  # x_B = 1 - x_A
    
    # Vapour-liquid equilibrium for A and B
    residual_yA = K_A * x_A - y_A  # assumption: constant K-values at given T and P
    residual_yB = K_B * (1 - x_A) - (1 - y_A)  # y_B = 1 - y_A

    return [residual_zA, residual_zB, residual_yA]
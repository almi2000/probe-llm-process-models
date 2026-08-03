def residuals(u, params):
    psi, x_A, y_A = u  # Unpack unknowns
    zA = params['zA']  # Feed mole fraction of A
    K_A = params['K_A']  # Equilibrium constant for A
    K_B = params['K_B']  # Equilibrium constant for B
    
    x_B = 1 - x_A  # Liquid mole fraction of B (assumption: total liquid mole fraction is 1)
    y_B = 1 - y_A  # Vapour mole fraction of B (assumption: total vapour mole fraction is 1)
    
    # Residual for material balance on component A
    r1 = psi * y_A + (1 - psi) * x_A - zA  # Assumption: mass balance on A
    
    # Residual for equilibrium condition for A
    r2 = y_A / x_A - K_A  # Assumption: y_i = K_i * x_i for component A
    
    # Residual for equilibrium condition for B
    r3 = y_B / x_B - K_B  # Assumption: y_i = K_i * x_i for component B
    
    return [r1, r2, r3]
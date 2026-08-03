def residuals(u, params):
    # Unpack unknowns and parameters
    psi, x_A, y_A = u
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']
    
    # Assumptions:
    # 1. Isothermal flash drum operation
    # 2. Ideal gas behavior for vapour phase (y_i = K_i * x_i)
    # 3. Material balance on components A and B
    
    # Calculate liquid mole fraction of B
    x_B = 1 - x_A
    
    # Calculate vapour mole fraction of B
    y_B = 1 - y_A
    
    # Residual for material balance on component A
    res1 = zA - (psi * y_A + (1 - psi) * x_A)
    
    # Residual for material balance on component B
    res2 = (1 - zA) - (psi * y_B + (1 - psi) * x_B)
    
    # Residual for vapour-liquid equilibrium of component A
    res3 = y_A - K_A * x_A
    
    return [res1, res2, res3]
def residuals(u, params):
    psi, x_A, y_A = u  # Unpack unknowns: vapour fraction, liquid mole fraction of A, vapour mole fraction of A
    zA = params['zA']   # Feed mole fraction of A from parameters
    K_A = params['K_A']  # Equilibrium constant for component A
    K_B = params['K_B']  # Equilibrium constant for component B
    
    x_B = 1 - x_A  # Liquid mole fraction of B (assumption: total liquid mole fractions sum to 1)
    y_B = 1 - y_A  # Vapour mole fraction of B (assumption: total vapour mole fractions sum to 1)
    
    # Residual for material balance on component A
    r1 = psi * y_A + (1 - psi) * x_A - zA
    
    # Residual for equilibrium condition for component A
    r2 = y_A / x_A - K_A
    
    # Residual for equilibrium condition for component B
    r3 = y_B / x_B - K_B
    
    return [r1, r2, r3]
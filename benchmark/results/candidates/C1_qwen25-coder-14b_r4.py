def residuals(u, params):
    psi, x_A, y_A = u
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']
    
    # Assumption: The system is at a constant temperature and pressure where K-values are constant.
    # Assumption: Material balance on component A in the flash drum.
    # Assumption: Vapour-liquid equilibrium relationship holds for both components.
    
    x_B = 1 - x_A
    y_B = 1 - y_A
    
    # Residual for vapour-liquid equilibrium of component A
    r1 = y_A - K_A * x_A  # Equilibrium condition for A
    
    # Residual for vapour-liquid equilibrium of component B
    r2 = y_B - K_B * x_B  # Equilibrium condition for B
    
    # Residual for material balance on component A
    r3 = zA - (psi * y_A + (1 - psi) * x_A)  # Material balance for A
    
    return [r1, r2, r3]
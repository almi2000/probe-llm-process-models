def residuals(u, params):
    psi, x_A, y_A = u
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']
    
    # Assumption: Component B behaves similarly to component A in equilibrium calculations.
    x_B = 1 - x_A
    y_B = 1 - y_A
    
    # Residual 1: Vapour-liquid equilibrium for component A
    r1 = y_A - K_A * x_A
    
    # Residual 2: Vapour-liquid equilibrium for component B
    r2 = y_B - K_B * x_B
    
    # Residual 3: Material balance on the drum (feed basis)
    r3 = psi * y_A + (1 - psi) * x_A - zA
    
    return [r1, r2, r3]
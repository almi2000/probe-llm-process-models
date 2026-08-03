def residuals(u, params):
    # u = [psi, x_A, y_A]
    psi = u[0]
    x_A = u[1]
    y_A = u[2]
    
    # Read parameters
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']
    
    # Assumptions:
    # 1. Isothermal flash with constant K-values.
    # 2. Ideal behavior: y_i = K_i * x_i for each component.
    # 3. Feed is 1 mol, so material balances are on mole fractions.
    # 4. Liquid and vapor phases are in equilibrium.
    # 5. No other components.
    
    # Component material balance for A:
    # zA = psi * y_A + (1 - psi) * x_A
    residual1 = zA - psi * y_A - (1 - psi) * x_A
    
    # Vapor-liquid equilibrium for A:
    # y_A = K_A * x_A
    residual2 = y_A - K_A * x_A
    
    # Vapor-liquid equilibrium for B:
    # y_B = K_B * x_B
    # Since y_B = 1 - y_A and x_B = 1 - x_A
    residual3 = (1 - y_A) - K_B * (1 - x_A)
    
    return [residual1, residual2, residual3]
def residuals(u, params):
    # u = [psi, x_A, y_A]
    # params = {'zA': zA, 'K_A': K_A, 'K_B': K_B}
    psi = u[0]
    x_A = u[1]
    y_A = u[2]
    
    # Assumptions:
    # 1. Isothermal flash with constant K-values.
    # 2. Ideal behavior: y_i = K_i * x_i
    # 3. Feed is 1 mol, so material balances are on mole fraction basis.
    # 4. Binary system: x_B = 1 - x_A, y_B = 1 - y_A
    
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']
    
    # Vapour-liquid equilibrium for component A
    residual1 = y_A - K_A * x_A
    
    # Vapour-liquid equilibrium for component B
    residual2 = (1 - y_A) - K_B * (1 - x_A)
    
    # Component A material balance: F*zA = V*yA + L*x_A
    # Since F = 1, V = psi, L = 1 - psi
    residual3 = psi * y_A + (1 - psi) * x_A - zA
    
    return [residual1, residual2, residual3]
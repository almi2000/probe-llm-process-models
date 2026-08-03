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
    # 2. Ideal mixture with K_i = y_i / x_i.
    # 3. Feed is 1 mol, so material balances are on mole fractions.
    # 4. x_B = 1 - x_A, y_B = 1 - y_A (by definition of binary system).
    
    # Residual 1: Vapour-liquid equilibrium for component A
    # y_A = K_A * x_A
    r1 = y_A - K_A * x_A
    
    # Residual 2: Vapour-liquid equilibrium for component B
    # y_B = K_B * x_B => y_B = K_B * (1 - x_A)
    # Since y_B = 1 - y_A, we get: 1 - y_A = K_B * (1 - x_A)
    r2 = (1 - y_A) - K_B * (1 - x_A)
    
    # Residual 3: Component A material balance
    # F*zA = V*yA + L*x_A
    # Since F=1, V=psi, L=1-psi => psi*yA + (1-psi)*x_A - zA = 0
    r3 = psi * y_A + (1 - psi) * x_A - zA
    
    return [r1, r2, r3]
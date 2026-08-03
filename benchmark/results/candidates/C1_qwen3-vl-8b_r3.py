def residuals(u, params):
    # u = [psi, x_A, y_A]
    # params contains: zA, K_A, K_B
    psi = u[0]
    x_A = u[1]
    y_A = u[2]
    
    # Assumptions:
    # 1. Isothermal flash with constant K-values.
    # 2. Ideal behavior: y_i = K_i * x_i (Raoult's law approximation).
    # 3. Feed is 1 mol, so material balances are on a per-mole basis.
    # 4. Binary system: x_B = 1 - x_A, y_B = 1 - y_A.
    
    # Vapour-liquid equilibrium for component A:
    # y_A = K_A * x_A
    res1 = y_A - K_A * x_A
    
    # Vapour-liquid equilibrium for component B:
    # y_B = K_B * x_B = K_B * (1 - x_A)
    # Since y_B = 1 - y_A, we get:
    res2 = (1 - y_A) - K_B * (1 - x_A)
    
    # Component A material balance:
    # F*z_A = V*y_A + L*x_A
    # F = 1, so: z_A = psi * y_A + (1 - psi) * x_A
    res3 = zA - psi * y_A - (1 - psi) * x_A
    
    return [res1, res2, res3]
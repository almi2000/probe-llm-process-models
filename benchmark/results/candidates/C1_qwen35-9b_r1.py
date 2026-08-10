def residuals(u, params):
    """
    Residuals for isothermal flash drum calculations.
    
    Unknown vector u = [psi, x_A, y_A] where:
    - psi = V/F (vapour fraction)
    - x_A = liquid mole fraction of A
    - y_A = vapour mole fraction of A
    
    Assumptions:
    - Isothermal operation (K-values constant at given T,P)
    - Binary mixture (components A and B only)
    - VLE relationship: y_i = K_i * x_i
    - Feed basis F = 1 mol
    """
    psi, x_A, y_A = u
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']
    
    # Residual 1: Component A material balance
    # zA * F = psi * y_A + (1 - psi) * x_A, with F = 1
    r1 = zA - (psi * y_A + (1 - psi) * x_A)
    
    # Residual 2: Component B material balance
    # zB * F = psi * y_B + (1 - psi) * x_B
    # where zB = 1 - zA, y_B = 1 - y_A, x_B = 1 - x_A
    r2 = (1 - zA) - (psi * (1 - y_A) + (1 - psi) * (1 - x_A))
    
    # Residual 3: VLE relationship for component A
    # y_A = K_A * x_A
    r3 = y_A - K_A * x_A
    
    return [r1, r2, r3]
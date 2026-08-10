def residuals(u, params):
    """
    Compute residuals for isothermal flash drum equations.
    
    Unknowns u = [psi, xA, yA] where:
        psi = V/F (vapor fraction)
        xA = liquid mole fraction of A
        yA = vapor mole fraction of A
    
    Assumptions:
        - Isothermal operation at constant T and P
        - Constant K-values (K_A, K_B)
        - Ideal vapor-liquid equilibrium (y_i = K_i * x_i)
        - Binary mixture (xA + xB = 1, yA + yB = 1)
    """
    psi, xA, yA = u
    zA = params['zA']
    KA = params['KA']
    KB = params['KB']
    
    # Residual 1: Component A overall material balance (F*zA = V*yA + L*xA)
    # Normalized by F: zA = psi*yA + (1-psi)*xA
    r1 = psi * yA + (1 - psi) * xA - zA
    
    # Residual 2: Vapor-liquid equilibrium for component A
    # yA = KA * xA
    r2 = yA - KA * xA
    
    # Residual 3: Vapor mole fraction sum constraint (yA + yB = 1)
    # where yB = KB * xB and xB = 1 - xA
    yB = KB * (1 - xA)
    r3 = yA + yB - 1
    
    return [r1, r2, r3]
def residuals(u, params):
    """
    Compute residuals for isothermal flash drum VLE problem.
    
    Unknowns u = [psi, x_A, y_A] where:
        psi = V/F (vapor fraction)
        x_A = liquid mole fraction of A
        y_A = vapor mole fraction of A
    
    Assumptions:
        - Isothermal operation at constant T and P
        - K-values are constant (K-value method)
        - Ideal equilibrium behavior: y_i = K_i * x_i
        - Binary system with zA + zB = 1, xA + xB = 1, yA + yB = 1
    
    Material balances used:
        - Component A: zA = psi*yA + (1-psi)*xA
        - Equilibrium A: yA = K_A * xA
        - Equilibrium B: yB = K_B * xB => 1-yA = K_B*(1-xA)
    """
    psi, xA, yA = u
    zA, KA, KB = params['zA'], params['KA'], params['KB']
    
    # Residual 1: Component A material balance (F=1 mol basis)
    r1 = zA - psi * yA - (1 - psi) * xA
    
    # Residual 2: Equilibrium relation for component A
    r2 = yA - KA * xA
    
    # Residual 3: Equilibrium relation for component B (using yB = 1 - yA and xB = 1 - xA)
    r3 = (1 - yA) - KB * (1 - xA)
    
    return [r1, r2, r3]
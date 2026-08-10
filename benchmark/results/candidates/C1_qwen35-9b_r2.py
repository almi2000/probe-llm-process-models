def residuals(u, params):
    """
    Compute residuals for isothermal flash drum equilibrium problem.
    
    Unknown vector u = [psi, xA, yA] where:
        psi = V/F (vapour fraction)
        xA = liquid mole fraction of A
        yA = vapour mole fraction of A
    
    Assumptions:
        1. Isothermal operation at constant T and P
        2. Constant K-values independent of composition
        3. Ideal vapor-liquid equilibrium (y_i = K_i * x_i)
        4. Feed basis of 1 mol total
    
    Material balances and VLE equations:
        - Component A material balance: zA = psi*yA + (1-psi)*xA
        - VLE for A: yA = K_A * xA
        - VLE for B: (1-yA) = K_B * (1-xA)  [using xB=1-xA, yB=1-yA]
    """
    psi, xA, yA = u
    zA = params['zA']
    KA = params['KA']
    KB = params['KB']
    
    r1 = zA - (psi * yA + (1 - psi) * xA)  # Component A material balance
    r2 = yA - KA * xA                       # VLE for component A
    r3 = (1 - yA) - KB * (1 - xA)           # VLE for component B
    
    return [r1, r2, r3]
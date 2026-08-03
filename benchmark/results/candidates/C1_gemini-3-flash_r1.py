def residuals(u, params):
    """
    Calculates the residuals for an isothermal binary flash drum.
    
    Parameters:
    u : list or array
        The unknown vector [psi, xA, yA] where:
        psi : Vapour fraction (V/F)
        xA  : Liquid mole fraction of component A
        yA  : Vapour mole fraction of component A
    params : dict
        Dictionary containing 'zA' (feed mole fraction of A), 
        'KA' (K-value for A), and 'KB' (K-value for B).

    Assumptions:
    1. Steady-state operation.
    2. Isothermal and isobaric conditions (constant K-values).
    3. Binary system (A and B) where xB = 1 - xA and yB = 1 - yA.
    4. Feed basis F = 1 mol, such that psi = V/F = V.
    """
    psi, xA, yA = u
    zA = params['zA']
    KA = params['KA']
    KB = params['KB']

    # 1. Component material balance for A: F*zA = V*yA + L*xA
    # Dividing by F gives: zA = psi*yA + (1 - psi)*xA
    res1 = psi * yA + (1.0 - psi) * xA - zA

    # 2. Vapour-Liquid Equilibrium (VLE) for component A: yA = KA * xA
    res2 = yA - KA * xA

    # 3. Vapour-Liquid Equilibrium (VLE) for component B: yB = KB * xB
    # Using the constraints xB = 1 - xA and yB = 1 - yA
    res3 = (1.0 - yA) - KB * (1.0 - xA)

    return [res1, res2, res3]
def residuals(u, params):
    """
    Calculates the residuals for an isothermal flash drum separating a binary feed.

    Assumptions:
    1.  Feed basis is 1 mol (F=1).
    2.  No chemical reactions occur.
    3.  K-values are constant (as per problem statement).
    4.  The system is isothermal and isobaric (as per problem statement).
    5.  Vapour and liquid streams are in equilibrium (as per problem statement).
    6.  The system is binary (components A and B).

    Parameters:
    u (list): A list of three unknowns [psi, x_A, y_A]
              psi: Vapour fraction (V/F)
              x_A: Liquid mole fraction of component A
              y_A: Vapour mole fraction of component A
    params (dict): A dictionary of parameters {'zA', 'KA', 'KB'}
                   zA: Feed mole fraction of component A
                   KA: Vapour-liquid equilibrium K-value for component A
                   KB: Vapour-liquid equilibrium K-value for component B

    Returns:
    list: A list of three residuals, each of which should be zero at the solution.
    """
    # Unpack unknowns from the input vector u
    psi = u[0]  # Vapour fraction (V/F)
    x_A = u[1]  # Liquid mole fraction of A
    y_A = u[2]  # Vapour mole fraction of A

    # Unpack parameters from the params dictionary
    zA = params['zA']  # Feed mole fraction of A
    KA = params['KA']  # K-value for component A
    KB = params['KB']  # K-value for component B

    # Derived quantities based on the overall material balance (F=1)
    # V = psi * F = psi
    # L = F - V = 1 - psi
    # x_B = 1 - x_A (mole fraction of B in liquid)
    # y_B = 1 - y_A (mole fraction of B in vapour)

    # Residual 1: Component Material Balance for A
    # F * zA = V * yA + L * xA
    # Since F=1, V=psi, L=(1-psi):
    # zA = psi * yA + (1 - psi) * xA
    R1 = zA - (psi * y_A + (1 - psi) * x_A)

    # Residual 2: Vapour-Liquid Equilibrium (VLE) for component A
    # yA = KA * xA
    R2 = y_A - KA * x_A

    # Residual 3: Vapour-Liquid Equilibrium (VLE) for component B
    # yB = KB * xB
    # Substituting yB = (1 - yA) and xB = (1 - xA):
    # (1 - yA) = KB * (1 - xA)
    R3 = (1 - y_A) - KB * (1 - x_A)

    return [R1, R2, R3]
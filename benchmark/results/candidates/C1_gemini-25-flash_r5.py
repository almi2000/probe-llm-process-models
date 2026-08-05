def residuals(u, params):
    """
    Calculates the residuals for an isothermal flash drum separating a binary feed.

    Assumptions:
    1.  Feed basis is 1 mol.
    2.  Isothermal and isobaric conditions.
    3.  Vapour and liquid phases are in equilibrium.
    4.  K-values (K_A, K_B) are constant.
    5.  Binary system (components A and B).
    6.  No chemical reactions.
    7.  Single-stage flash.

    Parameters:
    u (list): A list of three unknowns [psi, x_A, y_A]
              psi: Vapour fraction (V/F)
              x_A: Liquid mole fraction of component A
              y_A: Vapour mole fraction of component A
    params (dict): A dictionary containing system parameters:
                   'zA': Feed mole fraction of component A
                   'K_A': K-value for component A (y_A = K_A * x_A)
                   'K_B': K-value for component B (y_B = K_B * x_B)

    Returns:
    list: A list of three residuals, each of which should be zero at the solution.
    """
    # Unpack the unknowns
    psi = u[0]  # Vapour fraction (V/F)
    x_A = u[1]  # Liquid mole fraction of A
    y_A = u[2]  # Vapour mole fraction of A

    # Unpack the parameters
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    # Component B mole fractions (derived from A)
    xB = 1 - x_A
    yB = 1 - y_A

    # Residual 1: Component A material balance
    # F * zA = V * yA + L * xA
    # With F=1, V=psi, L=(1-psi):
    # zA = psi * yA + (1 - psi) * xA
    res1 = zA - (psi * y_A + (1 - psi) * x_A)

    # Residual 2: Vapour-Liquid Equilibrium for component A
    # y_A = K_A * x_A
    res2 = y_A - K_A * x_A

    # Residual 3: Vapour-Liquid Equilibrium for component B
    # y_B = K_B * x_B
    # Substituting y_B = 1 - y_A and x_B = 1 - x_A:
    # (1 - y_A) = K_B * (1 - x_A)
    res3 = (1 - y_A) - K_B * (1 - x_A)

    return [res1, res2, res3]
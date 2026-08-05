def residuals(u, params):
    """
    Calculates the residuals for an isothermal flash drum separating a binary feed.

    Assumptions:
    1.  Constant K-values (K_A, K_B) for vapour-liquid equilibrium, independent of composition.
    2.  Isothermal and isobaric conditions within the drum.
    3.  Binary system (components A and B).
    4.  Feed basis of 1 mol.
    5.  Vapour and liquid streams leave in equilibrium.
    6.  Ideal mixing in both liquid and vapour phases (implied by constant K-values).

    Parameters:
    u (list or array): A list/array of the unknown variables [psi, x_A, y_A].
                       psi: Vapour fraction (V/F)
                       x_A: Liquid mole fraction of component A
                       y_A: Vapour mole fraction of component A
    params (dict): A dictionary containing the known parameters:
                   'zA': Feed mole fraction of component A
                   'K_A': K-value for component A
                   'K_B': K-value for component B

    Returns:
    list: A list of three residuals, each of which should be zero at the solution.
    """
    # Unpack the unknown variables
    psi = u[0]
    x_A = u[1]
    y_A = u[2]

    # Unpack the parameters
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    # Calculate residuals
    # Residual 1: Vapour-Liquid Equilibrium for component A (y_A = K_A * x_A)
    res1 = y_A - K_A * x_A

    # Residual 2: Vapour-Liquid Equilibrium for component B (y_B = K_B * x_B)
    # Using y_B = 1 - y_A and x_B = 1 - x_A
    res2 = (1 - y_A) - K_B * (1 - x_A)

    # Residual 3: Component A material balance (F * z_A = L * x_A + V * y_A)
    # With F=1, V=psi, L=1-psi
    res3 = zA - (1 - psi) * x_A - psi * y_A

    return [res1, res2, res3]
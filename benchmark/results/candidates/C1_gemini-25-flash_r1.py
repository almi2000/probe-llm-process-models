def residuals(u, params):
    """
    Calculates the residuals for an isothermal flash drum separating a binary feed.

    Assumptions:
    1. Isothermal and isobaric operation (implied by constant K-values).
    2. Binary system with components A and B.
    3. Vapour and liquid phases are in equilibrium (stated).
    4. Feed basis of 1 mol (stated).
    5. No chemical reactions, steady state operation.
    6. Ideal VLE behavior (constant K-values).

    Args:
        u (list or tuple): A list/tuple of the unknown variables [psi, x_A, y_A].
                           psi: Vapour fraction (V/F)
                           x_A: Liquid mole fraction of component A
                           y_A: Vapour mole fraction of component A
        params (dict): A dictionary containing the system parameters:
                       'zA': Feed mole fraction of component A
                       'K_A': Vapour-liquid equilibrium K-value for component A
                       'K_B': Vapour-liquid equilibrium K-value for component B

    Returns:
        list: A list of three residuals, which should be zero at the solution.
    """
    # Unpack unknowns
    psi, x_A, y_A = u

    # Unpack parameters
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    # Residual 1: Vapour-Liquid Equilibrium for component A
    # y_A = K_A * x_A
    res1 = y_A - K_A * x_A

    # Residual 2: Vapour-Liquid Equilibrium for component B
    # For a binary system, x_B = 1 - x_A and y_B = 1 - y_A.
    # So, y_B = K_B * x_B becomes (1 - y_A) = K_B * (1 - x_A)
    res2 = (1 - y_A) - K_B * (1 - x_A)

    # Residual 3: Component A Material Balance
    # F * z_A = V * y_A + L * x_A
    # Given F = 1, V = psi * F = psi, L = (1 - psi) * F = (1 - psi)
    # z_A = psi * y_A + (1 - psi) * x_A
    res3 = zA - (psi * y_A + (1 - psi) * x_A)

    return [res1, res2, res3]
def residuals(u, params):
    """
    Calculates the residuals for an isothermal flash drum separating a binary feed.

    Assumptions:
    1. Constant K-values (K_A, K_B) are given and apply at the drum temperature and pressure.
    2. The system is binary, consisting of components A and B.
    3. Vapour and liquid streams leave in equilibrium.
    4. Feed basis is 1 mol.
    5. The flash is isothermal and isobaric (implied by constant K-values).

    Parameters:
    u (list): A list of three unknowns [psi, x_A, y_A]
              psi: Vapour fraction (V/F)
              x_A: Liquid mole fraction of component A
              y_A: Vapour mole fraction of component A
    params (dict): A dictionary containing known parameters:
                   'zA': Feed mole fraction of component A
                   'K_A': Vapour-liquid equilibrium K-value for component A
                   'K_B': Vapour-liquid equilibrium K-value for component B

    Returns:
    list: A list of three residuals, each of which should be zero at the solution.
    """
    # Unpack unknowns from the input vector u
    psi, x_A, y_A = u

    # Unpack parameters from the params dictionary
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    # Residual 1: Vapour-Liquid Equilibrium for component A
    # y_A = K_A * x_A
    res1 = y_A - K_A * x_A

    # Residual 2: Vapour-Liquid Equilibrium for component B
    # We know x_B = 1 - x_A and y_B = 1 - y_A
    # So, y_B = K_B * x_B becomes (1 - y_A) = K_B * (1 - x_A)
    res2 = (1 - y_A) - K_B * (1 - x_A)

    # Residual 3: Overall Component Material Balance for A
    # F * z_A = L * x_A + V * y_A
    # Given F = 1 mol, V = psi * F = psi, and L = F - V = 1 - psi
    # So, z_A = (1 - psi) * x_A + psi * y_A
    res3 = zA - (1 - psi) * x_A - psi * y_A

    return [res1, res2, res3]
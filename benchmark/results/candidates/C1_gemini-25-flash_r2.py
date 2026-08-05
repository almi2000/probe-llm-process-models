def residuals(u, params):
    """
    Calculates the residuals for an isothermal flash drum separating a binary feed.

    Assumptions:
    1.  The system is at steady-state.
    2.  Vapour and liquid phases are in equilibrium.
    3.  K-values (K_A, K_B) are constant at the drum's temperature and pressure.
    4.  The feed basis is 1 mole.
    5.  The system is binary (components A and B).
    6.  Ideal gas and ideal liquid solution behavior (implied by constant K-values).

    Parameters:
    u (list or numpy array): A vector of unknowns [psi, x_A, y_A]
                             psi: Vapour fraction (V/F)
                             x_A: Liquid mole fraction of component A
                             y_A: Vapour mole fraction of component A
    params (dict): A dictionary containing known parameters:
                   'zA': Feed mole fraction of component A
                   'K_A': K-value for component A
                   'K_B': K-value for component B

    Returns:
    list: A list of three residuals, each of which should be zero at the solution.
    """
    # Unpack unknowns from the input vector u
    psi = u[0]  # Vapour fraction
    x_A = u[1]  # Liquid mole fraction of A
    y_A = u[2]  # Vapour mole fraction of A

    # Unpack parameters from the params dictionary
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    # Calculate mole fractions for component B
    x_B = 1.0 - x_A  # Liquid mole fraction of B
    y_B = 1.0 - y_A  # Vapour mole fraction of B

    # Define the three residuals:

    # Residual 1: Vapour-Liquid Equilibrium for component A
    # y_A = K_A * x_A
    res1 = y_A - K_A * x_A

    # Residual 2: Vapour-Liquid Equilibrium for component B
    # y_B = K_B * x_B  => (1 - y_A) = K_B * (1 - x_A)
    res2 = y_B - K_B * x_B

    # Residual 3: Component A Material Balance
    # F * z_A = V * y_A + L * x_A
    # Since F = 1, V = psi * F = psi, and L = (1 - psi) * F = (1 - psi)
    # z_A = psi * y_A + (1 - psi) * x_A
    res3 = zA - (psi * y_A + (1.0 - psi) * x_A)

    return [res1, res2, res3]
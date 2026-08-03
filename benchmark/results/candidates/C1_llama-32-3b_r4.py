def residuals(u, params):
    # Read input parameters
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    # Unpack unknown vector
    psi, x_A, y_A = u

    # Assume equilibrium vapor-liquid phase behavior (no non-equilibrium effects)
    assert 0 <= psi <= 1
    
    # Calculate residual for component A material balance
    res_A = zA - psi * K_A * x_A + psi * K_B * (1-x_A)  # Material balance equation

    # Calculate residual for component B material balance
    res_B = (1-zA) - psi * K_A * (1-x_A) + psi * K_B * x_A  # Material balance equation

    # Calculate residual for vapor phase composition equilibrium
    res_eq = y_A - K_A * x_A  # Vapor-liquid equilibrium equation

    return [res_A, res_B, res_eq]
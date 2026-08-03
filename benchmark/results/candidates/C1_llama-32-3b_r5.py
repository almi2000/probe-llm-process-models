def residuals(u, params):
    # Input parameters
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    # Unpack input vector u
    psi, x_A, y_A = u
    
    # Assume the system is incompressible and ideal gas for vapour phase
    # Also assume no liquid-vapour mass transfer (equilibrium)
    
    # Vapour-liquid equilibrium residual
    eq_residual = K_A * x_A - psi * y_A
    
    # Component material balance residual
    mb_residual = zA - psi * y_A + (1 - zA) * (1 - x_A)
    
    # Mole balance residual
    mb_residual_2 = 1 - psi - x_A - y_A
    
    return [eq_residual, mb_residual, mb_residual_2]
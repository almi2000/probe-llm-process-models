def residuals(u, params):
    # Unpack unknowns and parameters
    psi, x_A, y_A = u
    zA, K_A, K_B = params['zA'], params['K_A'], params['K_B']
    
    # Component material balances (assuming no accumulation)
    residual_V = 1 + psi * (y_A - zA)  # vapour component balance for A
    residual_L = x_A - zA  # liquid component balance for A
    
    # Vapour-liquid equilibrium
    residual_eq = y_A - K_A * x_A  # assuming equilibrium between phases
    
    return [residual_V, residual_L, residual_eq]
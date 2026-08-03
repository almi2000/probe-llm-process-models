def residuals(u, params):
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    # Unpack unknown vector u into psi, x_A, y_A
    psi, x_A, y_A = u
    
    # Assume the vapour phase is ideal (no non-ideal effects)
    # and use the given equilibrium constants to calculate y_A and y_B
    y_A = K_A * x_A
    y_B = K_B * x_A  # Use K_B for B since it's a binary system
    
    # Calculate the liquid mole fraction of B (xB) from xA
    x_B = 1 - x_A
    
    # Assume the vapour phase is ideal and use the given equilibrium constants to calculate y_A and y_B
    # Calculate the residual for psi (vapour fraction)
    psi_res = psi - y_A / (y_A + y_B)  # Corrected calculation of psi
    
    # Calculate the residual for xA (liquid mole fraction of A)
    xA_res = x_A - x_A  # Since we are in equilibrium, this should be zero
    xB_res = x_B - (1 - x_A)  # This is the residual for the liquid phase
    
    # Calculate the residual for yA (vapour mole fraction of A)
    yA_res = y_A - K_A * x_A  # This is the residual for the vapour phase
    
    return [psi_res, xA_res, yA_res]
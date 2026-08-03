def residuals(u, params):
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    # assume u is a vector [psi, x_A, y_A]
    psi, x_A, y_A = u
    
    # vapour-liquid equilibrium
    x_B = 1 - x_A  # assumption: liquid mole fractions sum to 1
    y_B = 1 - y_A  # assumption: vapour mole fractions sum to 1
    K_x_ratio = (y_A / x_A) - K_A
    K_y_ratio = (y_B / x_B) - K_B
    
    # component material balance
    A_balance = zA - x_A - psi * y_A
    B_balance = 1 - zA - x_A - psi * y_A
    
    return [K_x_ratio, K_y_ratio, A_balance, B_balance]
def residuals(u, params):
    zA = params['zA']
    K_A = params['K_A']
    K_B = params['K_B']

    u = [u[0], u[1], u[2]]  # unpack u into psi, x_A, y_A

    # vapour-liquid equilibrium
    eqn1 = u[0] * (K_A * u[2] + u[1]) - 1  # psi * K_A * y_A + psi * x_A = 1
    
    # component material balance
    eqn2 = zA * u[1] - u[2] + K_B * (u[0] * u[2] / u[0])  # zA * x_A - y_A + K_B * y_A

    # vapour phase equilibrium for B
    eqn3 = (1 - zA) * u[1] - (1 - u[2]) + K_A * ((1 - u[2]) / u[0])  # zB * x_A - yB + K_A * yB

    return [eqn1, eqn2, eqn3]
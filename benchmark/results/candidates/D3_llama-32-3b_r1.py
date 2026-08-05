import math

def residuals(u, params):
    # Extract parameters from input dictionary
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']

    # Calculate K values using modified Raoult's law
    def K_A(x_A, x_B):
        gamma_A = math.exp(math.log(gamma_A) + x_B**2 * (tau_BA*(G_BA/(x_A + x_B*G_BA))**2 + tau_AB*G_AB/(x_B + x_A*G_AB)**2))
        return gamma_A * Psat_A / P

    def K_B(x_A, x_B):
        gamma_B = math.exp(math.log(gamma_B) + x_A**2 * (tau_AB*(G_AB/(x_B + x_A*G_AB))**2 + tau_BA*G_BA/(x_A + x_B*G_BA)**2))
        return gamma_B * Psat_B / P

    # Equilibrium relations
    def eq1(x_A, y_A):
        return K_A(x_A, 1-x_A) - y_A

    def eq2(y_A, x_A):
        return K_B(x_A, 1-x_A) - y_A

    # Material balance for component A
    def mb_A(y_A, x_A):
        return y_A - x_A

    # Calculate vapour fraction psi = V/F
    u[0] = (K_A(u[1], u[2]) * u[2] + K_B(u[1], u[2])) / (K_A(u[1], u[2]) + K_B(u[1], u[2]))

    # Calculate residuals
    r1 = eq1(u[1], u[2])
    r2 = eq2(u[2], u[1])
    r3 = mb_A(u[2], u[1])

    return [r1, r2, r3]
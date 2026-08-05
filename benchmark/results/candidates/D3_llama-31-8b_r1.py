import numpy as np

def residuals(u, params):
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']

    # Calculate liquid and vapour phase mole fractions
    x_A, y_A = u

    # Calculate K-values using modified Raoult's law
    G_AB = np.exp(-alpha*tau_AB)
    G_BA = np.exp(-alpha*tau_BA)

    K_A = (G_BA/(x_A + (1-x_A)*G_BA))**2 * tau_BA / Psat_A / P + G_AB / (1 - x_A + x_A*G_AB)**2 * tau_AB
    K_B = (G_AB/(1 - x_A + x_A*G_AB))**2 * tau_AB / Psat_B / P + G_BA / (x_A + (1-x_A)*G_BA)**2 * tau_BA

    # Calculate vapour and liquid phase mole fractions
    y_B = 1 - y_A
    x_B = 1 - x_A

    # Equilibrium relations
    residual_1 = K_A*y_A - x_A  # Component A equilibrium relation
    residual_2 = K_B*y_B - x_B  # Component B equilibrium relation
    residual_3 = (y_A + y_B) - u[0]  # Vapour phase mole fraction constraint

    return [residual_1, residual_2, residual_3]
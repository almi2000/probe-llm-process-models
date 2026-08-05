import math

def residuals(u, params):
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']

    # assume u = [psi, x_A, y_A]
    psi, x_A, y_A = u

    # calculate vapour-liquid equilibrium coefficients
    G_AB = math.exp(-alpha*tau_AB)
    G_BA = math.exp(-alpha*tau_BA)

    K_A = params['gamma_A'] * Psat_A / P  # gamma_A is assumed to be a parameter
    K_B = (1 - y_A) * params['gamma_B'] * Psat_B / P  # gamma_B is assumed to be a parameter

    # calculate activity coefficients using NRTL model
    ln_gamma_A = x_A**2 * (tau_BA*(G_BA/(x_A + (1-x_A)*G_BA))**2 + tau_AB*G_AB/((1-x_A) + x_A*G_AB)**2)
    ln_gamma_B = (1-x_A)**2 * (tau_AB*(G_AB/((1-x_A) + x_A*G_AB))**2 + tau_BA*G_BA/(x_A + (1-x_A)*G_BA)**2)

    # calculate residuals
    residual_1 = K_A*y_A - x_A*K_A  # equilibrium relation for component A
    residual_2 = K_B*(1-y_A) - (1-x_A)*K_B  # equilibrium relation for component B
    residual_3 = psi - ((x_A*K_A + (1-x_A)*K_B) / (x_A*Psat_A/P + (1-x_A)*Psat_B/P))  # component-A material balance

    return [residual_1, residual_2, residual_3]
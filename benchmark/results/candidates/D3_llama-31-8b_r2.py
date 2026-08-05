import numpy as np

def residuals(u, params):
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']

    # calculate liquid and vapour phase mole fractions
    x_A, y_A = u
    x_B = 1 - x_A
    y_B = 1 - y_A

    # calculate K-values using modified Raoult's law
    G_AB = np.exp(-alpha*tau_AB)
    G_BA = np.exp(-alpha*tau_BA)

    K_A = (G_BA/(x_A + x_B*G_BA))**2 * tau_BA + G_AB/((1-x_A)*G_AB)**2 * tau_AB
    K_A *= Psat_A / P
    K_B = (G_AB/(x_B + x_A*G_AB))**2 * tau_AB + G_BA/((1-x_B)*G_BA)**2 * tau_BA
    K_B *= Psat_B / P

    # calculate vapour fraction and mole fractions in vapour phase
    psi, = u
    V = psi  # assumption: F is the total feed flow rate (mole/s)
    L = 1 - psi
    y_A_vapour = K_A * x_A / (K_A * x_A + K_B * x_B)

    # calculate residuals for equilibrium and material balance equations
    residual_equilibrium_A = y_A - y_A_vapour
    residual_equilibrium_B = y_B - (1 - y_A_vapour)
    residual_material_balance_A = zA - (x_A * L + y_A_vapour * V)

    return [residual_equilibrium_A, residual_equilibrium_B, residual_material_balance_A]
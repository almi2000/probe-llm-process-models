import numpy as np

def residuals(u, params):
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']

    # Assume V and F are the vapour and liquid flow rates, respectively
    psi, x_A, y_A = u

    # Calculate mole fractions in liquid phase
    x_B = 1 - x_A
    
    # Calculate activity coefficients using NRTL model
    G_AB = np.exp(-alpha*tau_AB)
    G_BA = np.exp(-alpha*tau_BA)
    
    gamma_A = x_B**2 * ( tau_BA*(G_BA/(x_A + x_B*G_BA))**2 + tau_AB*G_AB/(x_B + x_A*G_AB)**2 )
    gamma_B = x_A**2 * ( tau_AB*(G_AB/(x_B + x_A*G_AB))**2 + tau_BA*G_BA/(x_A + x_B*G_BA)**2 )

    # Calculate K-values using modified Raoult's law
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P

    # Equilibrium relations (residuals)
    residual_eq1 = y_A - K_A * x_A  # A component equilibrium relation
    residual_eq2 = y_A - (K_A * x_A + K_B * x_B)  # B component equilibrium relation (not used, redundant)

    # Component-A material balance
    residual_massbal = psi - zA / (zA + (1-zA)*(1-x_A))  # Assume V/F = psi

    return [residual_eq1, residual_massbal, residual_eq2]
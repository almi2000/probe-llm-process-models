import numpy as np

def residuals(u, params):
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']

    # Assume psi, xA and yA are the vapour fraction, liquid mole fraction of A,
    # and vapour mole fraction of A respectively
    psi, x_A, y_A = u
    
    # Calculate liquid mole fraction of B (xB) and vapour mole fraction of B (yB)
    x_B = 1 - x_A
    y_B = 1 - y_A

    # Calculate K-values for each component using modified Raoult's law
    G_AB = np.exp(-alpha*tau_AB)
    G_BA = np.exp(-alpha*tau_BA)

    K_A = (G_BA/(x_A + x_B*G_BA))**2 * tau_BA / Psat_A/P + G_AB/(x_B + x_A*G_AB)**2 * tau_AB
    K_B = (G_AB/(x_B + x_A*G_AB))**2 * tau_AB / Psat_B/P + G_BA/(x_A + x_B*G_BA)**2 * tau_BA

    # Calculate activity coefficients for each component using the NRTL model
    ln_gamma_A = x_B**2 * (tau_BA*K_B**2 + tau_AB*K_A**2)
    ln_gamma_B = x_A**2 * (tau_AB*K_A**2 + tau_BA*K_B**2)

    # Calculate gamma values for each component from their activity coefficients
    gamma_A = np.exp(ln_gamma_A)
    gamma_B = np.exp(ln_gamma_B)

    # Calculate K-values for each component using modified Raoult's law
    K_A_calc = gamma_A * Psat_A / P
    K_B_calc = gamma_B * Psat_B / P

    # Calculate residuals (each residual should be zero at the solution)
    residual_1 = y_A - psi*K_A_calc/(psi*K_A_calc + (1-psi)*K_B_calc)  # Component A material balance
    residual_2 = x_A - zA/(zA/K_A + (1-zA)/K_B)  # Component A material balance in the liquid phase
    residual_3 = K_A - K_A_calc  # Equilibrium relation for component A

    return [residual_1, residual_2, residual_3]
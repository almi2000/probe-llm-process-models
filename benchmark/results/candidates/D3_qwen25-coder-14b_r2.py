import numpy as np

def residuals(u, params):
    psi, x_A, y_A = u  # Unpack variables: vapour fraction, liquid mole fraction of A, and vapour mole fraction of A
    zA = params['zA']  # Feed mole fraction of A
    Psat_A = params['Psat_A']  # Pure-component saturation pressure of A
    Psat_B = params['Psat_B']  # Pure-component saturation pressure of B
    P = params['P']  # Drum pressure
    tau_AB = params['tau_AB']  # Binary interaction parameter between A and B
    tau_BA = params['tau_BA']  # Binary interaction parameter between B and A
    alpha = params['alpha']  # Non-randomness parameter

    x_B = 1 - x_A  # Liquid mole fraction of B (assumption: total liquid mole fraction is 1)
    y_B = 1 - y_A  # Vapour mole fraction of B (assumption: total vapour mole fraction is 1)

    G_AB = np.exp(-alpha * tau_AB)  # Calculate G_AB
    G_BA = np.exp(-alpha * tau_BA)  # Calculate G_BA

    # Calculate ln(gamma_A) using the NRTL model
    ln_gamma_A = x_B**2 * (tau_BA * (G_BA / (x_A + x_B * G_BA))**2 + tau_AB * G_AB / (x_B + x_A * G_AB)**2)
    
    # Calculate ln(gamma_B) using the NRTL model
    ln_gamma_B = x_A**2 * (tau_AB * (G_AB / (x_B + x_A * G_AB))**2 + tau_BA * G_BA / (x_A + x_B * G_AB)**2)

    # Calculate K-values for A and B using modified Raoult's law
    K_A = np.exp(ln_gamma_A) * Psat_A / P
    K_B = np.exp(ln_gamma_B) * Psat_B / P

    # Equilibrium relation for component A: y_A = psi * x_A / (psi * x_A + (1 - psi) * zA)
    residual1 = y_A - psi * x_A / (psi * x_A + (1 - psi) * zA)

    # Equilibrium relation for component B: y_B = psi * x_B / (psi * x_B + (1 - psi) * (1 - zA))
    residual2 = y_B - psi * x_B / (psi * x_B + (1 - psi) * (1 - zA))

    # Material balance for component A: F*zA = V*y_A + L*x_A
    # Since F = 1, V = psi, and L = 1 - psi, this simplifies to:
    residual3 = zA - y_A * psi - x_A * (1 - psi)

    return [residual1, residual2, residual3]
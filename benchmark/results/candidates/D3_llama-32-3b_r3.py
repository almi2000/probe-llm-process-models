import numpy as np

def residuals(u, params):
    # Unpack parameters from input dictionary
    zA, Psat_A, Psat_B, P, tau_AB, tau_BA, alpha = params['zA'], params['Psat_A'], params['Psat_B'], params['P'], params['tau_AB'], params['tau_BA'], params['alpha']

    # Unpack feed and vapour-liquid equilibrium data
    u1, u2, u3 = u

    # Assume P is constant (isobaric process)
    gamma_A = np.exp(tau_AB/np.sqrt(u3)) / (u3 + tau_BA * u2**2)  # NRTL model for binary system
    gamma_B = np.exp(tau_BA/np.sqrt(u3)) / (u3 + tau_AB * u1**2)

    # Calculate K-values using modified Raoult's law
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P

    # Component-A material balance
    residuals_u1 = u1 - K_A * (u3 - u1)  # vapour-liquid equilibrium for component A

    # Equilibrium relations
    residuals_u2 = u2 - K_B * (u3 - u2)
    residuals_u3 = u3 - K_A * u1 - K_B * u2

    return [residuals_u1, residuals_u2, residuals_u3]
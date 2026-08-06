import numpy as np

def residuals(u, params):
    """
    Calculates the residuals for an isothermal, isobaric flash drum separating a binary feed.
    The system uses the NRTL model for non-ideal vapor-liquid equilibrium.

    Assumptions:
    1. The feed basis is 1 mole (F=1).
    2. The vapor fraction psi = V/F, so V = psi and L = 1 - psi.
    3. Component B mole fractions are derived from A: x_B = 1 - x_A, y_B = 1 - y_A.
    4. The system is at equilibrium.
    5. Mole fractions (x_A, y_A) and vapor fraction (psi) are within their physical bounds [0, 1].
       The NRTL denominators are assumed to be non-zero, which holds for valid mole fractions
       and positive G_AB, G_BA values.
    
    Parameters:
    u (list or array): A list/array containing the current estimates for the variables:
                       u[0] = psi (vapor fraction, V/F)
                       u[1] = x_A (liquid mole fraction of A)
                       u[2] = y_A (vapor mole fraction of A)
    params (dict): A dictionary containing fixed parameters:
                   'zA': Feed mole fraction of A
                   'Psat_A': Pure-component saturation pressure of A
                   'Psat_B': Pure-component saturation pressure of B
                   'P': Drum pressure
                   'tau_AB': NRTL binary interaction parameter tau_AB
                   'tau_BA': NRTL binary interaction parameter tau_BA
                   'alpha': NRTL non-randomness parameter alpha

    Returns:
    list: A list of three residuals, which should be zero at the solution:
          [res1, res2, res3]
          res1: Equilibrium relation for component A (y_A - K_A * x_A)
          res2: Equilibrium relation for component B (y_B - K_B * x_B)
          res3: Overall material balance for component A (zA - (psi * y_A + (1 - psi) * x_A))
    """
    # Unpack variables from u
    psi, x_A, y_A = u

    # Unpack parameters from params
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']

    # Calculate mole fractions for component B
    x_B = 1.0 - x_A
    y_B = 1.0 - y_A

    # Calculate NRTL parameters G_AB and G_BA
    G_AB = np.exp(-alpha * tau_AB)
    G_BA = np.exp(-alpha * tau_BA)

    # Calculate NRTL activity coefficients (gamma_A, gamma_B)
    # Denominators for NRTL equations
    denom_A_term1 = x_A + x_B * G_BA
    denom_A_term2 = x_B + x_A * G_AB
    
    # Note: denom_B_term1 is the same as denom_A_term2, and denom_B_term2 is denom_A_term1
    
    ln_gamma_A = x_B**2 * ( tau_BA * (G_BA / denom_A_term1)**2 + tau_AB * G_AB / denom_A_term2**2 )
    ln_gamma_B = x_A**2 * ( tau_AB * (G_AB / denom_A_term2)**2 + tau_BA * G_BA / denom_A_term1**2 )
    
    gamma_A = np.exp(ln_gamma_A)
    gamma_B = np.exp(ln_gamma_B)

    # Calculate K-values using modified Raoult's law
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P

    # Formulate the three residuals
    # Residual 1: Component A VLE equilibrium
    res1 = y_A - K_A * x_A

    # Residual 2: Component B VLE equilibrium
    res2 = y_B - K_B * x_B

    # Residual 3: Component A overall material balance
    # F=1, V=psi, L=1-psi
    res3 = zA - (psi * y_A + (1 - psi) * x_A)

    return [res1, res2, res3]
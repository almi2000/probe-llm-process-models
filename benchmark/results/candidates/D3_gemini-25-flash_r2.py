import numpy as np

def residuals(u, params):
    """
    Calculates the residuals for an isothermal, isobaric flash drum separating a binary mixture.
    The system uses the NRTL model for liquid phase non-ideality.

    Args:
        u (list): A list containing the current estimates for [psi, x_A, y_A], where:
                  - psi (float): Vapour fraction (V/F).
                  - x_A (float): Liquid mole fraction of component A.
                  - y_A (float): Vapour mole fraction of component A.
        params (dict): A dictionary containing system parameters:
                       - 'zA' (float): Feed mole fraction of component A.
                       - 'Psat_A' (float): Pure-component saturation pressure of A.
                       - 'Psat_B' (float): Pure-component saturation pressure of B.
                       - 'P' (float): Drum pressure.
                       - 'tau_AB' (float): NRTL binary interaction parameter tau_AB.
                       - 'tau_BA' (float): NRTL binary interaction parameter tau_BA.
                       - 'alpha' (float): NRTL non-randomness parameter.

    Returns:
        list: A list of three residuals, each of which should be zero at the solution.
    """
    # Unpack variables from u
    psi, x_A, y_A = u

    # Unpack parameters from params dictionary
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']

    # --- Assumptions made for this model: ---
    # 1. The feed is on a 1-mol basis (F=1), so V = psi and L = 1 - psi.
    # 2. The system is binary, so x_B = 1 - x_A and y_B = 1 - y_A.
    # 3. The vapour phase is ideal (fugacity coefficient phi_i_vap = 1),
    #    as implied by the modified Raoult's law K_i = gamma_i * Psat_i / P.
    # 4. The liquid phase non-ideality is accurately described by the NRTL model.
    # 5. The process is isothermal and isobaric.
    # 6. All input parameters are valid and within physically meaningful ranges
    #    (e.g., pressures are positive, mole fractions are between 0 and 1).
    # 7. Numerical stability: A small epsilon is added to denominators in NRTL
    #    equations to prevent division by zero if mole fractions are exactly 0 or 1.

    # Calculate derived liquid mole fraction
    x_B = 1 - x_A

    # Calculate NRTL parameters G_AB and G_BA
    G_AB = np.exp(-alpha * tau_AB)
    G_BA = np.exp(-alpha * tau_BA)

    # Calculate NRTL activity coefficients (gamma_A, gamma_B)
    # Define terms for denominators to improve readability and prevent repeated calculations
    # Add a small epsilon for numerical stability to prevent division by zero
    epsilon = 1e-12 

    den_A_term1 = np.maximum(x_A + x_B * G_BA, epsilon)
    den_A_term2 = np.maximum(x_B + x_A * G_AB, epsilon)

    den_B_term1 = np.maximum(x_B + x_A * G_AB, epsilon)
    den_B_term2 = np.maximum(x_A + x_B * G_BA, epsilon)

    ln_gamma_A = x_B**2 * ( tau_BA * (G_BA / den_A_term1)**2 + tau_AB * G_AB / den_A_term2**2 )
    ln_gamma_B = x_A**2 * ( tau_AB * (G_AB / den_B_term1)**2 + tau_BA * G_BA / den_B_term2**2 )

    gamma_A = np.exp(ln_gamma_A)
    gamma_B = np.exp(ln_gamma_B)

    # Calculate K-values using modified Raoult's law
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P

    # Formulate the three residuals:
    # 1. Equilibrium relation for component A: y_A = K_A * x_A
    res1 = y_A - K_A * x_A

    # 2. Equilibrium relation for component B: y_B = K_B * x_B
    #    Since y_B = 1 - y_A and x_B = 1 - x_A for a binary system:
    res2 = (1 - y_A) - K_B * (1 - x_A)

    # 3. Component A material balance: F * z_A = V * y_A + L * x_A
    #    On a 1-mol feed basis (F=1), V = psi, L = 1 - psi:
    #    z_A = psi * y_A + (1 - psi) * x_A
    res3 = z_A - (psi * y_A + (1 - psi) * x_A)

    return [res1, res2, res3]
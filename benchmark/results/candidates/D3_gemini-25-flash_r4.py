import numpy as np

def residuals(u, params):
    """
    Calculates the residuals for an isothermal, isobaric flash drum separating a binary feed.

    Args:
        u (list): A list containing the variables to solve for: [psi, x_A, y_A]
                  psi: Vapour fraction (V/F)
                  x_A: Liquid mole fraction of component A
                  y_A: Vapour mole fraction of component A
        params (dict): A dictionary containing process parameters:
                       zA: Feed mole fraction of component A
                       Psat_A: Pure-component saturation pressure of A
                       Psat_B: Pure-component saturation pressure of B
                       P: Drum pressure
                       tau_AB: NRTL binary interaction parameter tau_AB
                       tau_BA: NRTL binary interaction parameter tau_BA
                       alpha: NRTL non-randomness parameter alpha

    Returns:
        list: A list of three residuals, each of which should be zero at the solution.
              Residual 1: Equilibrium relation for component A (y_A - K_A * x_A)
              Residual 2: Equilibrium relation for component B (y_B - K_B * x_B)
              Residual 3: Component A material balance (zA - psi * y_A - (1 - psi) * x_A)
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

    # --- Assumptions ---
    # 1. The feed is on a 1-mol basis (F=1).
    # 2. The system is isothermal and isobaric.
    # 3. Vapor and liquid phases are in equilibrium.
    # 4. Modified Raoult's Law is used for VLE (K_i = gamma_i * Psat_i / P).
    # 5. The NRTL model accurately describes liquid-phase non-ideality.
    # 6. Mole fractions (x_A, y_A) and vapor fraction (psi) are physically valid (between 0 and 1).
    # 7. The system is binary, meaning x_B = 1 - x_A and y_B = 1 - y_A.

    # Derived liquid and vapor mole fractions for component B
    x_B = 1.0 - x_A
    y_B = 1.0 - y_A

    # Calculate NRTL activity coefficients
    # G_AB and G_BA parameters
    G_AB = np.exp(-alpha * tau_AB)
    G_BA = np.exp(-alpha * tau_BA)

    # Denominators for NRTL activity coefficient calculations
    # These denominators are guaranteed to be positive for valid mole fractions (x_A, x_B > 0)
    # since G_AB and G_BA are always positive (exp of a real number).
    den_A_term1 = x_A + x_B * G_BA
    den_A_term2 = x_B + x_A * G_AB
    den_B_term1 = x_B + x_A * G_AB
    den_B_term2 = x_A + x_B * G_BA

    # Calculate ln(gamma_A)
    ln_gamma_A = x_B**2 * (
        tau_BA * (G_BA / den_A_term1)**2 +
        tau_AB * (G_AB / den_A_term2)**2
    )
    gamma_A = np.exp(ln_gamma_A)

    # Calculate ln(gamma_B)
    ln_gamma_B = x_A**2 * (
        tau_AB * (G_AB / den_B_term1)**2 +
        tau_BA * (G_BA / den_B_term2)**2
    )
    gamma_B = np.exp(ln_gamma_B)

    # Calculate K-values using modified Raoult's Law
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P

    # Define the three residuals

    # Residual 1: Equilibrium relation for component A (y_A = K_A * x_A)
    residual_1 = y_A - K_A * x_A

    # Residual 2: Equilibrium relation for component B (y_B = K_B * x_B)
    residual_2 = y_B - K_B * x_B

    # Residual 3: Component A material balance (F*zA = V*yA + L*xA)
    # On a 1-mol feed basis, F=1. V = psi*F = psi. L = (1-psi)*F = (1-psi).
    residual_3 = zA - (psi * y_A + (1.0 - psi) * x_A)

    return [residual_1, residual_2, residual_3]
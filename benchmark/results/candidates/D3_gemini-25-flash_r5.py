import math

def residuals(u, params):
    """
    Calculates the residuals for an isothermal, isobaric flash drum separating a binary mixture.

    Args:
        u (list): A list containing the variables [psi, x_A, y_A], where:
                  psi (float) = V/F, the vapor fraction.
                  x_A (float) = Liquid phase mole fraction of component A.
                  y_A (float) = Vapor phase mole fraction of component A.
        params (dict): A dictionary containing process parameters:
                       'zA' (float) = Feed mole fraction of component A.
                       'Psat_A' (float) = Pure-component saturation pressure of A.
                       'Psat_B' (float) = Pure-component saturation pressure of B.
                       'P' (float) = Drum pressure.
                       'tau_AB' (float) = NRTL binary interaction parameter tau_AB.
                       'tau_BA' (float) = NRTL binary interaction parameter tau_BA.
                       'alpha' (float) = NRTL non-randomness parameter.

    Returns:
        list: A list of three residuals, each of which should be zero at the solution:
              [res1, res2, res3]
              res1: Equilibrium relation for component A (y_A - K_A * x_A)
              res2: Equilibrium relation for component B (y_B - K_B * x_B)
              res3: Component-A material balance (z_A - (psi * y_A + (1 - psi) * x_A))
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
    # 1. The feed basis is 1 mole (F=1).
    # 2. The system is isothermal and isobaric.
    # 3. Vapor and liquid phases are in equilibrium.
    # 4. The vapor phase is ideal (implied by K_i = gamma_i * Psat_i / P).
    # 5. Liquid phase activity coefficients are given by the NRTL model as specified.
    # 6. All input parameters are positive and physically meaningful.
    # 7. Mole fractions x_A, y_A are between 0 and 1, and psi is between 0 and 1.
    #    A numerical solver using these residuals should enforce these bounds.

    # Derived mole fractions
    x_B = 1 - x_A
    y_B = 1 - y_A

    # Calculate NRTL parameters G_AB and G_BA
    G_AB = math.exp(-alpha * tau_AB)
    G_BA = math.exp(-alpha * tau_BA)

    # Calculate NRTL activity coefficients (gamma_A and gamma_B)
    # Denominators for NRTL equations
    denom_A_term1 = x_A + x_B * G_BA
    denom_A_term2 = x_B + x_A * G_AB
    denom_B_term1 = x_B + x_A * G_AB # Same as denom_A_term2
    denom_B_term2 = x_A + x_B * G_BA # Same as denom_A_term1

    # Calculate ln(gamma_A)
    # The terms in the NRTL equation for ln(gamma_A)
    term1_ln_gamma_A = tau_BA * (G_BA / denom_A_term1)**2
    term2_ln_gamma_A = tau_AB * G_AB / (denom_A_term2)**2
    ln_gamma_A = x_B**2 * (term1_ln_gamma_A + term2_ln_gamma_A)
    gamma_A = math.exp(ln_gamma_A)

    # Calculate ln(gamma_B)
    # The terms in the NRTL equation for ln(gamma_B)
    term1_ln_gamma_B = tau_AB * (G_AB / denom_B_term1)**2
    term2_ln_gamma_B = tau_BA * G_BA / (denom_B_term2)**2
    ln_gamma_B = x_A**2 * (term1_ln_gamma_B + term2_ln_gamma_B)
    gamma_B = math.exp(ln_gamma_B)

    # Calculate K-values using modified Raoult's law
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P

    # Calculate the three residuals
    # Residual 1: Equilibrium relation for component A (y_A = K_A * x_A)
    res1 = y_A - K_A * x_A

    # Residual 2: Equilibrium relation for component B (y_B = K_B * x_B)
    res2 = y_B - K_B * x_B

    # Residual 3: Component-A Material Balance (on a 1-mol feed basis, F=1)
    # F * zA = V * yA + L * xA
    # 1 * zA = psi * yA + (1 - psi) * xA
    res3 = zA - (psi * y_A + (1 - psi) * x_A)

    return [res1, res2, res3]
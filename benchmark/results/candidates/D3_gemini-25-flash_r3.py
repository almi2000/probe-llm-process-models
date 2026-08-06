import math

def residuals(u, params):
    """
    Calculates the residuals for an isothermal, isobaric flash drum separating a binary feed.
    The system uses non-ideal VLE with the NRTL model for activity coefficients.

    Args:
        u (list): A list containing the variables to solve for: [psi, x_A, y_A]
                  psi: Vapour fraction (V/F)
                  x_A: Liquid mole fraction of component A
                  y_A: Vapour mole fraction of component A
        params (dict): A dictionary containing fixed parameters:
                       zA: Feed mole fraction of component A
                       Psat_A: Pure-component saturation pressure of A
                       Psat_B: Pure-component saturation pressure of B
                       P: Drum pressure
                       tau_AB: NRTL binary interaction parameter tau_AB
                       tau_BA: NRTL binary interaction parameter tau_BA
                       alpha: NRTL non-randomness parameter alpha

    Returns:
        list: A list of three residuals, which should be zero at the solution.
              [res1, res2, res3]
              res1: Residual for component A equilibrium (y_A - K_A * x_A)
              res2: Residual for component B equilibrium (y_B - K_B * x_B)
              res3: Residual for component A material balance (zA - (psi*y_A + (1-psi)*x_A))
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

    # Derived liquid and vapor mole fractions for component B
    x_B = 1.0 - x_A
    y_B = 1.0 - y_A

    # Calculate NRTL G parameters
    G_AB = math.exp(-alpha * tau_AB)
    G_BA = math.exp(-alpha * tau_BA)

    # Calculate NRTL activity coefficients (ln_gamma_i first)
    # Denominators for NRTL equations
    denom_A_term1 = x_A + x_B * G_BA
    denom_A_term2 = x_B + x_A * G_AB
    denom_B_term1 = x_B + x_A * G_AB # Same as denom_A_term2
    denom_B_term2 = x_A + x_B * G_BA # Same as denom_A_term1

    # NRTL equations for ln(gamma_A) and ln(gamma_B)
    # ln(gamma_A) = x_B**2 * ( tau_BA*(G_BA/(x_A + x_B*G_BA))**2 + tau_AB*G_AB/(x_B + x_A*G_AB)**2 )
    ln_gamma_A = x_B**2 * ( tau_BA * (G_BA / denom_A_term1)**2 + tau_AB * G_AB / denom_A_term2**2 )
    # ln(gamma_B) = x_A**2 * ( tau_AB*(G_AB/(x_B + x_A*G_AB))**2 + tau_BA*G_BA/(x_A + x_B*G_BA)**2 )
    ln_gamma_B = x_A**2 * ( tau_AB * (G_AB / denom_B_term1)**2 + tau_BA * G_BA / denom_B_term2**2 )

    gamma_A = math.exp(ln_gamma_A)
    gamma_B = math.exp(ln_gamma_B)

    # Calculate K-values using modified Raoult's law
    # K_i = gamma_i * Psat_i / P
    K_A = gamma_A * Psat_A / P
    K_B = gamma_B * Psat_B / P

    # Formulate the three residuals

    # Residual 1: Component A equilibrium relation
    # y_A = K_A * x_A
    res1 = y_A - K_A * x_A

    # Residual 2: Component B equilibrium relation
    # y_B = K_B * x_B
    res2 = y_B - K_B * x_B

    # Residual 3: Component A material balance
    # F * z_A = V * y_A + L * x_A
    # Assumption: On a 1-mol feed basis, F=1. Therefore, V=psi and L=1-psi.
    # 1 * z_A = psi * y_A + (1 - psi) * x_A
    res3 = zA - (psi * y_A + (1.0 - psi) * x_A)

    return [res1, res2, res3]
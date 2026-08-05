def residuals(u, params):
    import math

    psi, xA, yA = u  # psi = V/F (vapor fraction), xA = liquid mole frac A, yA = vapor mole frac A

    zA = params["zA"]
    Psat_A = params["Psat_A"]
    Psat_B = params["Psat_B"]
    P = params["P"]
    tau_AB = params["tau_AB"]
    tau_BA = params["tau_BA"]
    alpha = params["alpha"]

    # Assumptions:
    # - Binary system, isothermal/isobaric flash; F = 1 mol basis.
    # - NRTL binary parameters (tau_AB, tau_BA, alpha) are given directly (dimensionless).
    # - Vapor phase is ideal (modified Raoult's law): K_i = gamma_i * Psat_i / P.
    # - Both liquid and vapor phases are present (0 < psi < 1) at the solution.

    xB = 1.0 - xA
    yB = 1.0 - yA

    GAB = math.exp(-alpha * tau_AB)
    GBA = math.exp(-alpha * tau_BA)

    ln_gammaA = xB**2 * (
        tau_BA * (GBA / (xA + xB * GBA))**2
        + tau_AB * GAB / (xB + xA * GAB)**2
    )
    ln_gammaB = xA**2 * (
        tau_AB * (GAB / (xB + xA * GAB))**2
        + tau_BA * GBA / (xA + xB * GBA)**2
    )

    gammaA = math.exp(ln_gammaA)
    gammaB = math.exp(ln_gammaB)

    K_A = gammaA * Psat_A / P
    K_B = gammaB * Psat_B / P

    # Equilibrium relations
    r1 = yA - K_A * xA
    r2 = yB - K_B * xB

    # Component-A material balance (F = 1 mol): zA = psi*yA + (1-psi)*xA
    r3 = zA - psi * yA - (1.0 - psi) * xA

    return [r1, r2, r3]

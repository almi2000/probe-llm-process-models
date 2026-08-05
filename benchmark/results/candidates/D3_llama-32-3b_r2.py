import math
from typing import Dict, List

def residuals(u: List[float], params: Dict) -> List[float]:
    # Extract parameters from input dictionary
    zA, Psat_A, Psat_B, P, tau_AB, tau_BA, alpha = params.values()
    
    # Calculate vapour fraction psi and component mole fractions x_A and y_A
    psi, x_A, y_A = u
    
    # Check if the system is at equilibrium (psi should be between 0 and 1)
    assert math.isclose(psi, 1 - psi), "System is not at equilibrium"
    
    # Calculate liquid-phase activity coefficients gamma_A and gamma_B
    G_AB = math.exp(-alpha * tau_AB)
    G_BA = math.exp(-alpha * tau_BA)
    ln_gamma_A = x_A**2 * (tau_BA*(G_BA/(x_A + x_B*G_BA))**2 + tau_AB*G_AB/(x_B + x_A*G_AB)**2)
    ln_gamma_B = x_B**2 * (tau_AB*(G_AB/(x_B + x_A*G_AB))**2 + tau_BA*G_BA/(x_A + x_B*G_BA)**2)
    gamma_A = math.exp(ln_gamma_A)
    gamma_B = math.exp(ln_gamma_B)
    
    # Check for non-ideal behaviour
    assert math.isclose(gamma_A * Psat_A / P, psi), "Non-ideal behaviour not accounted for"
    assert math.isclose(gamma_B * Psat_B / P, 1 - psi), "Non-ideal behaviour not accounted for"
    
    # Calculate residuals
    residual_psi = (psi - u[0])**2  # Vapour fraction
    residual_xA = (x_A - zA)**2  # Component A mole fraction
    residual_yA = (y_A - zA * x_A)**2  # Component A mass fraction
    
    return [residual_psi, residual_xA, residual_yA]
import math

def residuals(u, params):
    # Extract parameters from input dictionary
    zA = params['zA']
    Psat_A = params['Psat_A']
    Psat_B = params['Psat_B']
    P = params['P']
    tau_AB = params['tau_AB']
    tau_BA = params['tau_BA']
    alpha = params['alpha']

    # Calculate K-values
    gamma_A = math.exp(-alpha*tau_AB) * (Psat_A/P)
    gamma_B = math.exp(-alpha*tau_BA) * (Psat_B/P)

    # Equilibrium relations
    eq1 = gamma_A - u[0]*zA  # Vapour-liquid equilibrium for component A
    eq2 = gamma_B - u[0]*(1-zA)  # Vapour-liquid equilibrium for component B

    # Component-A material balance
    xB = 1 - u[1]
    yA = u[1]/(u[0]*zA + u[1]*xB)
    eq3 = yA - zA  # Material balance for component A

    return [eq1, eq2, eq3]  # Return list of residuals
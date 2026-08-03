def rhs(t, y, params):
    # Assuming constant inlet flow rates and no mass transfer between phases
    F = params['F']
    V = params['V']

    # Inlet concentrations (mol/m^3)
    CAin = params['CAin']
    CBin = params['CBin']

    # Reaction rate constants
    k = params['k']

    # Calculate the volumetric reaction rates for A and B
    dC_A_dt = -2 * k * y[0] * y[0]
    dC_B_dt = 2 * k * y[0]

    # Return the time derivative of the state vector
    return [dC_A_dt, dC_B_dt]
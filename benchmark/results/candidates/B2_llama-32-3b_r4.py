def rhs(t, y, params):
    # Inlet volumetric flow rate and concentrations
    Fin = params['Fin']
    CAin = params['CAin']
    CBin = params['CBin']

    # First-order reaction rate constant
    k = params['k']

    # Time derivatives of the state variables
    dC_A_dt = -k * y[0]  # Concentration of species A decreases due to reaction
    dC_B_dt = k * y[0]   # Concentration of species B increases due to reaction

    # Volume increase due to constant flow rate
    dV_dt = Fin  # Liquid volume increases with time

    return [dC_A_dt, dC_B_dt, dV_dt]
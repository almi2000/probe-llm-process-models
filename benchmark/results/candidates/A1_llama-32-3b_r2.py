def rhs(t, y, params):
    # Assume constant liquid density and isothermal process
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # constant reactor volume (m^3)

    # Inlet concentrations in mol/m^3
    CAin = params['CAin']
    CBin = params['CBin']

    k = params['k']  # first-order reaction rate constant (1/s)

    # Calculate outlet concentrations using material balance for species A and B
    CAout = y[0] - F * CAin / V
    CBout = y[1] + F * CBin / V

    # Rate of reaction for species A to B
    dCBdt = k * y[0]

    return [dCBdt, CAout]
def rhs(t, y, params):
    # Assuming constant density and no mass transfer with the surroundings
    Fin = params['Fin']  # volumetric flow rate (1/s)
    k = params['k']     # reaction rate constant (1/s)
    CAin = params['CAin']  # inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of B (mol/m^3)

    # Calculate the change in volume over time
    dVdt = Fin

    # Calculate the reaction rate
    r_A = -k * y[0]       # reaction rate of A (1/s)
    r_B = k * y[0]        # reaction rate of B (1/s)

    # Calculate the change in concentration of A and B over time
    dCAdt = Fin * CAin - r_A  # change in concentration of A (1/s)
    dCBdt = Fin * CBin + r_B  # change in concentration of B (1/s)

    return [dCAdt, dCBdt, dVdt]  # time derivatives of C_A, C_B, V
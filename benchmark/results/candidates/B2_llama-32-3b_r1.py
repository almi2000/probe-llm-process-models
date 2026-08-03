def rhs(t, y, params):
    # Constants and inputs
    Fin = params['Fin']  # volumetric flow rate (m^3/s)
    k = params['k']     # reaction rate constant (1/s)
    CAin = params['CAin']  # inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of B (mol/m^3)

    # State vector
    C_A, C_B, V = y

    # Output concentrations are given by the feed
    CA_out = CAin
    CB_out = CBin

    # Volume increases with time according to the flow rate
    dVdt = Fin  # m^3/s

    # Mass balance for species A
    dC_Adt = -k * C_A + (CA_in * Fin) / V  # mol/m^3/s

    # Mass balance for species B
    dC_Bdt = k * C_A - (CB_out * Fin) / V  # mol/m^3/s

    return [dC_Adt, dC_Bdt, dVdt]
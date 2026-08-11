def rhs(t, y, params):
    CA, CB = y
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # CSTR mass balance: accumulation = in - out + reaction
    # Reaction 2A -> B: r = k*C_A^2, A consumed at 2*r, B produced at 1*r
    dCAdt = (F/V) * (CAin - CA) - 2 * k * CA**2
    dCBdt = (F/V) * (CBin - CB) + k * CA**2

    return [dCAdt, dCBdt]

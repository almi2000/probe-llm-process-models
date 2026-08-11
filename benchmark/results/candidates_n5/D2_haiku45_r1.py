def rhs(t, y, params):
    # Assumptions: isothermal CSTR, constant volume, perfect mixing, constant density
    CA, CB, CC, CD = y
    F, V = params['F'], params['V']
    k1, k2, k3 = params['k1'], params['k2'], params['k3']
    CAin, CBin, CCin, CDin = params['CAin'], params['CBin'], params['CCin'], params['CDin']

    # Van de Vusse: A->B (r1), B->C (r2), 2A->D (r3, A consumed at 2*r3)
    r1, r2, r3 = k1*CA, k2*CB, k3*CA**2

    dCA_dt = (F/V)*(CAin - CA) - r1 - 2*r3
    dCB_dt = (F/V)*(CBin - CB) + r1 - r2
    dCC_dt = (F/V)*(CCin - CC) + r2
    dCD_dt = (F/V)*(CDin - CD) + r3

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]

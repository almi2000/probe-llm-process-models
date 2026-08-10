def rhs(t, y, params):
    # Assumptions: 
    # 1. Constant liquid volume V (constant density).
    # 2. Perfect mixing (Outlet concentration = Reactor concentration).
    # 3. Isothermal operation (k is constant).
    # 4. Irreversible first-order reaction A -> B with rate -r_A = k * C_A.
    # 5. Stoichiometry is 1:1, so r_B = -r_A.
    
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    CA = y[0]
    CB = y[1]

    # Mass balance for A: d(CA)/dt = (F/V)*(CAin - CA) + r_A
    # where r_A = -k * CA
    dCA_dt = (F / V) * (CAin - CA) - k * CA

    # Mass balance for B: d(CB)/dt = (F/V)*(CBin - CB) + r_B
    # where r_B = k * CA (assuming 1 mol A -> 1 mol B)
    dCB_dt = (F / V) * (CBin - CB) + k * CA

    return [dCA_dt, dCB_dt]
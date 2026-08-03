def rhs(t, y, params):
    # Unpack state vector and parameters
    CA, CB, V = y
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Assumptions:
    # 1. The reactor is perfectly mixed and isothermal.
    # 2. Liquid density is constant.
    # 3. No outflow, only inflow.
    # 4. Reaction A -> B is first-order with rate constant k.

    # Time derivatives
    dCA_dt = -k * CA + (Fin / V) * (CAin - CA)  # Material balance for species A
    dCB_dt = k * CA + (Fin / V) * (CBin - CB)   # Material balance for species B
    dV_dt = Fin                                # Volume increase due to inflow

    return [dCA_dt, dCB_dt, dV_dt]
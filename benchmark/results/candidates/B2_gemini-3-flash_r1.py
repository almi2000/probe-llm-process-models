def rhs(t, y, params):
    """
    Time derivatives for a semi-batch isothermal reactor.
    State vector y = [CA, CB, V]
    Assumptions:
    1. Perfect mixing (uniform concentration and temperature).
    2. Constant density (volumetric flow rates are additive, dV/dt = Fin).
    3. Isothermal operation (rate constant k is constant).
    4. Irreversible first-order reaction A -> B.
    """
    CA, CB, V = y
    
    # Extract parameters
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Total mass balance (constant density): dV/dt = Fin - Fout
    # Since there is no outflow, Fout = 0
    dV_dt = Fin
    
    # Species mole balance: d(Ci*V)/dt = Fin*Ci_in - Fout*Ci + ri*V
    # d(CA*V)/dt = V*(dCA/dt) + CA*(dV/dt) = Fin*CAin - k*CA*V
    # dCA/dt = (Fin*CAin - CA*Fin)/V - k*CA
    dCA_dt = (Fin * (CAin - CA) / V) - k * CA
    
    # d(CB*V)/dt = V*(dCB/dt) + CB*(dV/dt) = Fin*CBin + k*CA*V
    # dCB/dt = (Fin*CBin - CB*Fin)/V + k*CA
    dCB_dt = (Fin * (CBin - CB) / V) + k * CA
    
    return [dCA_dt, dCB_dt, dV_dt]
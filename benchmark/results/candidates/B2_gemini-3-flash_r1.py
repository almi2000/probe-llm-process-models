def rhs(t, y, params):
    """
    Differential equations for a semi-batch stirred reactor.
    
    Assumptions:
    1. Constant liquid density: The total volume change is governed solely by the inlet flow rate (dV/dt = Fin).
    2. Perfectly mixed: Concentrations CA and CB are uniform throughout the reactor volume V.
    3. Isothermal operation: The rate constant k remains constant over time.
    4. Reaction stoichiometry: A -> B is first-order, so rate r = k * CA (mol/m^3/s).
    5. Mass balance: d(V*Ci)/dt = Fin*Ci_in + ri*V (where ri is the volumetric rate of production).
    """
    # Unpack state vector
    CA, CB, V = y
    
    # Extract parameters from dictionary
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Volume balance: dV/dt = Fin - Fout (Fout = 0)
    dV_dt = Fin
    
    # Species A balance: d(V*CA)/dt = Fin*CAin - k*CA*V
    # Applying product rule: V*(dCA/dt) + CA*(dV/dt) = Fin*CAin - k*CA*V
    # Rearranging: dCA/dt = (Fin*(CAin - CA) / V) - k*CA
    dCA_dt = (Fin * (CAin - CA) / V) - k * CA
    
    # Species B balance: d(V*CB)/dt = Fin*CBin + k*CA*V
    # Applying product rule: V*(dCB/dt) + CB*(dV/dt) = Fin*CBin + k*CA*V
    # Rearranging: dCB/dt = (Fin*(CBin - CB) / V) + k * CA
    dCB_dt = (Fin * (CBin - CB) / V) + k * CA
    
    return [dCA_dt, dCB_dt, dV_dt]
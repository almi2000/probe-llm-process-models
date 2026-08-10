def rhs(t, y, params):
    # Constants and input parameters
    F = params['F']
    V = params['V']
    
    # Concentrations of inlet species
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    CEin = params['CEin']
    
    k1, k2, k3, k4 = params['k1'], params['k2'], params['k3'], params['k4']

    # Concentrations of species at time t
    CA, CB, CC, CD, CE = y
    
    # Inflow concentrations due to mixing and dilution
    CAin_out = (CAin * F / V) * (1 + k2 * CA)
    CBin_out = (CBin * F / V) * (1 + k3 * CB)
    
    # Net generation rates of species
    dCA_dt = -k2 * CA + k1 * (CB ** 2) - k4 * CB + CDin
    dB_dt = -(k3 * CB - k4 * CB) - k1 * (CB ** 2) + k2 * CA - k3 * CB + CDin
    dCC_dt = k1 * (CB ** 2)
    dCD_dt = k3 * CB
    dCE_dt = k1 * (CB ** 2) + k2 * CA
    
    # Return the net rates of change of species concentrations
    return [dCA_dt, dB_dt, dCC_dt, dCD_dt, dCE_dt]
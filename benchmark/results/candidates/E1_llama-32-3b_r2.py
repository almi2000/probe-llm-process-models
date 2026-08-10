def rhs(t, y, params):
    # Assume constant inlet concentrations and flow rates
    FA, FB, FC, FD, FE = params['CAin'], params['CBin'], params['CCin'], params['CDin'], params['CEin']
    
    F, V = params['F'], params['V']  # volumetric flow rate and liquid volume
    
    k1, k2, k3, k4 = params['k1'], params['k2'], params['k3'], params['k4']
    
    CA, CB, CC, CD, CE = y  # species concentrations (mol/m^3)
    
    # Inflow rates
    dCA_dt_in = -FA * CA / V
    dB_dt_in = -FB * CB / V
    dCC_dt_in = FC * CB / V + k1 * CB **2 / V
    dCD_dt_in = FD * CB / V + k3 * CB / V
    dCE_dt_in = FE * CB / V + k2 * CA / V + 2 * k1 * CB **2 / V
    
    # Outflow rates (assuming constant flow rate)
    dCA_dt_out = -F * CA
    dB_dt_out = -F * CB
    dCC_dt_out = -F * CC
    dCD_dt_out = -F * CD
    dCE_dt_out = -F * CE
    
    # Net generation rates
    dCA_dt = dCA_dt_in + dCA_dt_out - k2 * CA / V
    dB_dt = dB_dt_in + dB_dt_out + k3 * CB / V - k4 * CB / V
    dCC_dt = dCC_dt_in + dCC_dt_out + k1 * CB **2 / V
    dCD_dt = dCD_dt_in + dCD_dt_out + k3 * CB / V - k4 * CB / V
    dCE_dt = dCE_dt_in + dCE_dt_out + k2 * CA / V + 2 * k1 * CB **2 / V
    
    return [dCA_dt, dB_dt, dCC_dt, dCD_dt, dCE_dt]
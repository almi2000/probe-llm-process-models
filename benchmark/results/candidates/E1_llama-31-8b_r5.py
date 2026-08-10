import numpy as np

def rhs(t, y, params):
    # Assuming constant liquid density and that all concentrations are in mol/m^3
    F = params['F']  # m^3/s
    V = params['V']  # m^3
    k1 = params['k1']  # s^-1
    k2 = params['k2']  # s^-1
    k3 = params['k3']  # s^-1
    k4 = params['k4']  # s^-1
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3
    CCin = params['CCin']  # mol/m^3
    CDin = params['CDin']  # mol/m^3
    CEin = params['CEin']  # mol/m^3
    
    CA, CB, CC, CD, CE = y
    
    r1 = k1 * CB**2
    r2 = k2 * CA
    r3 = k3 * CB
    r4 = k4 * CB
    
    dCA_dt = (F * CAin - F * CA + r2) / V
    dCB_dt = (F * CBin - F * CB - 2*r1 - r3 - r4) / V
    dCC_dt = (F * CCin + r1 + r3) / V
    dCD_dt = (F * CDin + r3 + r4) / V
    dCE_dt = (F * CEin + 2*r1 + r2) / V
    
    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]
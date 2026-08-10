import numpy as np

def rhs(t, y, params):
    F = params['F']  # mol/s
    V = params['V']  # m^3
    k1 = params['k1']  # s^-1
    k2 = params['k2']  # s^-1
    k3 = params['k3']  # s^-1
    k4 = params['k4']  # s^-1
    CAin, CBin, CCin, CDin, CEin = params['CAin'], params['CBin'], params['CCin'], params['CDin'], params['CEin']  # mol/m^3
    
    # Calculate outflow rates (mol/s)
    FA, FB, FC, FD, FE = F * (y[0] + CAin), F * (y[1] + CBin), F * (y[2] + CCin), F * (y[3] + CDin), F * (y[4] + CEin)
    
    # Net generation rates (mol/s) using mass-action kinetics
    r1 = k1 * (y[1] + CBin)**2  # R1: 2 B -> C + 2 E
    r2 = k2 * (y[0] + CAin)  # R2: A -> E
    r3 = k3 * (y[1] + CBin)  # R3: B -> C + D
    r4 = k4 * (y[1] + CBin)  # R4: B -> A + D
    
    # Species mole balances: accumulation = inflow - outflow + net generation
    dCA_dt = FA / V - y[0] * F / V + r2 - r4
    dCB_dt = FB / V - y[1] * F / V - 2*r1 - r3 - r4
    dCC_dt = FC / V - y[2] * F / V + r1 + r3
    dCD_dt = FD / V - y[3] * F / V + r3 + r4
    dCE_dt = FE / V - y[4] * F / V + r1 + r2
    
    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]
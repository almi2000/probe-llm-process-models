import numpy as np

def rhs(t, y, params):
    # assume constant liquid density and temperature (isothermal)
    F = params['F']
    V = params['V']
    
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    k4 = params['k4']
    
    CAin, CBin, CCin, CDin, CEin = params['CAin'], params['CBin'], params['CCin'], params['CDin'], params['CEin']
    
    # calculate outflow rates
    FC_A = F * CAin
    FC_B = F * CBin
    FC_C = F * CCin
    FC_D = F * CDin
    FC_E = F * CEin
    
    # calculate net generation rates (mass-action kinetics)
    r1 = k1 * y[1]**2  # R1: 2 B -> C + 2 E
    r2 = k2 * y[0]     # R2: A   -> E
    r3 = k3 * y[1]     # R3: B   -> C + D
    r4 = k4 * y[1]     # R4: B   -> A + D
    
    FC_A_net = -r2 * V  # net generation rate of species A
    FC_B_net = -r1 * 2 * V - r3 * V - r4 * V  # net generation rate of species B
    FC_C_net = r1 * 1 * V + r3 * V  # net generation rate of species C
    FC_D_net = r3 * V  # net generation rate of species D
    FC_E_net = r2 * V + r1 * 2 * V  # net generation rate of species E
    
    # calculate accumulation rates (dC/dt = d(CV)/dt / V)
    dCA_dt = (FC_A - FC_A_net) / V
    dCB_dt = (FC_B - FC_B_net) / V
    dCC_dt = (FC_C - FC_C_net) / V
    dCD_dt = (FC_D - FC_D_net) / V
    dCE_dt = (FC_E - FC_E_net) / V
    
    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]
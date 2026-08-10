import numpy as np

def rhs(t, y, params):
    # Assume constant liquid density and volumetric flow rate
    F = params['F']
    V = params['V']
    
    CAin, CBin, CCin, CDin, CEin = params.values()[5:]
    
    k1, k2, k3, k4 = params['k1'], params['k2'], params['k3'], params['k4']
    
    # Calculate net generation rates (mass-action kinetics)
    r1 = k1 * y[1]**2  # R1:  2 B -> C + 2 E
    r2 = k2 * y[0]     # R2:  A   -> E
    r3 = k3 * y[1]     # R3:  B   -> C + D
    r4 = k4 * y[1]     # R4:  B   -> A + D
    
    # Calculate accumulation terms (inflow - outflow)
    dCA_dt = (F * CAin / V) - F * y[0] / V
    dCB_dt = (F * CBin / V) - F * y[1] / V - r3 - r4  # R3 and R4 consume B
    dCC_dt = (F * CCin / V) + r1 + r3              # R1 produces C, R3 produces C
    dCD_dt = (F * CDin / V) + r3                  # R3 produces D
    dCE_dt = (F * CEin / V) + r2 + 2*r1            # R2 and R1 produce E
    
    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]
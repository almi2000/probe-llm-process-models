import numpy as np

def rhs(t, y, params):
    # Assume all parameters are in SI units and constant
    F = params['F']
    V = params['V']
    
    # Reaction rates (assuming first-order reactions)
    r1 = -params['k1'] * y[0]  # A -> B: moles/s
    r2 = -params['k2'] * y[1]  # B -> C: moles/s
    r3 = -2 * params['k3'] * y[0]**2  # 2A -> D: moles/s
    
    # Material balance equations for each species (mol/m^3)
    dCA_dt = (params['CAin']*F/V - r1) / V  # A
    dCB_dt = (params['CBin']*F/V + r1 - r2) / V  # B
    dCC_dt = (params['CCin']*F/V + r2) / V  # C
    dCD_dt = (params['CDin']*F/V + r3) / V  # D
    
    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]
import numpy as np

def rhs(t, y, params):
    # Assuming constant density and no outflow
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    C_A, C_B, V = y
    
    dC_A_dt = -k * C_A * V  # First-order reaction rate equation
    dC_B_dt = k * C_A * V   # Conservation of mass for species B
    
    # Mass balance on the reactor: dV/dt = Fin (constant flow rate)
    dV_dt = Fin
    
    return [dC_A_dt, dC_B_dt, dV_dt]
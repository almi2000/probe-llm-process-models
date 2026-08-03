import numpy as np

def rhs(t, y, params):
    # Assuming constant density and isothermal conditions
    CA, CB = y
    
    F, V, k, CAin, CBin = params.values()
    
    # Calculate reaction rate (mol/m^3/s)
    r = k * CA**2
    
    # Mass balance for species A: accumulation + input - output - reaction = 0
    dCA_dt = (-r * V / F) + CAin - CA
    
    # Mass balance for species B: accumulation + input - output = 0
    dCB_dt = r * V / F + CBin - CB
    
    return [dCA_dt, dCB_dt]
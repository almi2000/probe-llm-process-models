import numpy as np

def rhs(t, y, params):
    # Assuming constant liquid density and isothermal conditions
    CA, CB = y  # Unpack state vector
    
    F, V, k, CAin, CBin = params.values()  # Extract parameters from dict
    
    # Calculate reaction rate (mol of A reacted per m^3 per s)
    r = k * CA**2
    
    # Calculate net flow rates of species A and B
    dCA_dt = (F * CAin - F * CA - V * r) / V  # d(CA)/dt = (F*CAin - F*CA - V*r)/V
    dCB_dt = (F * CBin + F * CA**2/V - F * CB) / V  # d(CB)/dt = (F*CBin + F*(CA^2/V) - F*CB)/V
    
    return [dCA_dt, dCB_dt]
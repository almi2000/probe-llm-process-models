import numpy as np

def rhs(t, y, params):
    # Assuming constant liquid density and isothermal conditions
    CA = y[0]
    CB = y[1]
    
    F = params['F']  # m^3/s
    V = params['V']  # m^3
    
    # Calculate the volumetric flow rate of species A leaving the reactor
    dCA_dt = (params['CAin'] * F - CA * F / V + k * CA * V) / V
    dCB_dt = (-k * CA * V + params['CBin'] * F) / V
    
    return [dCA_dt, dCB_dt]

# Assuming the reaction rate constant is already defined elsewhere
k = 0.1  # s^-1 (example value)
import numpy as np

def rhs(t, y, params):
    # assuming constant liquid density and isothermal conditions
    CA, CB = y
    
    F, V, k, CAin, CBin = params.values()
    
    # calculate reaction rate r (mol of reaction per m^3 per s)
    r = k * CA**2
    
    # calculate the change in concentrations over time
    dCA_dt = (-2*r*V + F*(CAin - CA)) / V  # assuming constant volume and density
    dCB_dt = (r*V + F*(CBin - CB)) / V
    
    return [dCA_dt, dCB_dt]
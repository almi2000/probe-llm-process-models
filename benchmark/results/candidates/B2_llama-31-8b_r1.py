import numpy as np

def rhs(t, y, params):
    # Assuming constant liquid density and no change in volume due to reaction
    rho = 1e3  # Typical value of liquid density (kg/m^3)
    
    CA, CB, V = y
    
    Fin, k, CAin, CBin = params.values()
    
    dCA_dt = -k * CA * V + CAin * Fin / rho  # Eq. for dC_A/dt
    dCB_dt = k * CA * V + CBin * Fin / rho  # Eq. for dC_B/dt
    dV_dt = Fin / rho  # Eq. for dV/dt
    
    return [dCA_dt, dCB_dt, dV_dt]
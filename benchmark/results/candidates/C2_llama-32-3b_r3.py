import numpy as np

def rhs(t, y, params):
    # Assuming constant liquid density
    rho = 1000  # kg/m^3 (SI units)
    
    F0, R, V1, V2, k, CA0, CB0 = params['F0'], params['R'], params['V1'], params['V2'], params['k'], params['CA0'], params['CB0']
    
    # Calculate the volumetric flow rates
    F1 = (F0 - R) / rho * V1  # Reactor 1's inlet flow rate
    F2 = (F0 - R) / rho * V2  # Reactor 2's inlet flow rate
    
    # Update CA and CB concentrations in reactor 1 using the first-order reaction kinetics
    CA1, CB1, CA2, CB2 = y
    
    dCA1dt = -k * CA1 + (F1/V1) * CA0
    dCB1dt = k * CA1 - (F1/V1) * CB0
    
    # Update CA and CB concentrations in reactor 2 using the first-order reaction kinetics
    dCA2dt = -k * CA2 + (F2/V2) * CA1
    dCB2dt = k * CA2 - (F2/V2) * CB1
    
    return np.array([dCA1dt, dCB1dt, dCA2dt, dCB2dt])
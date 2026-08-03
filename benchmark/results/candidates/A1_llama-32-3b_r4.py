import numpy as np

def rhs(t, y, params):
    F, V, k, CAin, CBin = params['F'], params['V'], params['k'], params['CAin'], params['CBin']
    
    # Assuming constant liquid density rho (not provided in the problem)
    # For simplicity, we assume it's approximately 1000 kg/m^3 for water
    rho = 1000
    
    # Volumetric flow rate F is already given in m^3/s
    # No conversion needed
    
    # Concentrations are already in mol/m^3
    
    # Calculate the change in volume over time due to the flow rate
    dVdt = -F * rho
    
    # Time derivatives of concentrations using material balance equations
    CA, CB = y
    dCA_dt = (CBin - CA) / V - k * CA
    dB_dt = k * CA
    
    return np.array([dCA_dt, dB_dt])
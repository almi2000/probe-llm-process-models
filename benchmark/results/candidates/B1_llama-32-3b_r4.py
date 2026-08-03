import numpy as np

def rhs(t, y, params):
    # Assumption: The reaction rate is given by the Arrhenius equation
    k = params['k0'] * np.exp(-params['Ea']/(params['R']*y[2]))
    
    # Calculate the heat of reaction per mole
    dHr_per_mole = -params['dHr']
    
    # Calculate the heat transfer rate (assuming constant density and volume)
    rho = params['rho']
    V = params['V']
    dQ_dt = -UA * (y[2] - params['Tc'])  # UA is assumed to be a constant
    
    # Calculate the change in temperature due to reaction and cooling
    dT_dt = (-dHr_per_mole * k * y[0] + dQ_dt) / (rho*Cp*V)
    
    # Calculate the change in concentrations due to reaction and mixing
    dC_A_dt = (-k*y[0])  # Assuming first-order reaction
    dC_B_dt = (k*y[0])
    dC_B_dt += F * (params['CAin'] - y[1])  # Inlet concentration of B
    
    return np.array([dC_A_dt, dC_B_dt, dT_dt])
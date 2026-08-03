import numpy as np
from scipy.integrate import solve_ivp

def rhs(t, y, params):
    # Assumption: The reaction rate is given by the Arrhenius equation.
    k = params['k0'] * np.exp(-params['Ea']/(params['R']*y[2]))
    
    # Calculate the heat of reaction
    dHr = -params['dHr']
    
    # Calculate the cooling rate using Newton's law of cooling
    Q = -UA*(y[2]-Tc)
    
    # Calculate the change in temperature due to reaction and cooling
    dT = k*y[0]*dHr/Q
    
    # Calculate the change in concentrations due to reaction
    dCA = -k*y[0]
    dB = k*y[0]  # Assuming stoichiometric relation A -> B
    
    # Calculate the change in concentrations due to mixing and flow-in
    dCAin = (params['F']*CAin)/(V)
    dBin = (params['F']*CBin)/(V)
    
    # Update state vector
    y[0] += dCA + dCAin  # Accumulation term
    y[1] += dB + dBin  # Accumulation term
    y[2] += dT  # Accumulation term
    
    return np.array([dCA, dB, dT])
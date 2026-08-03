import numpy as np

def rhs(t, y, params):
    # Unpack parameters from dictionary
    F = params['F']  # Feed flow rate (m^3/s)
    V = params['V']  # Volume of reactor (m^3)
    k0 = params['k0']  # Pre-exponential factor (1/s)
    Ea = params['Ea']  # Activation energy (J/mol)
    R = params['R']  # Gas constant (J/(mol*K))
    dHr = params['dHr']  # Reaction enthalpy (J/mol)
    rho = params['rho']  # Density of liquid (kg/m^3)
    Cp = params['Cp']  # Heat capacity (J/(kg*K))
    UA = params['UA']  # Overall heat transfer coefficient (W/(m^2*K))
    Tin = params['Tin']  # Inlet temperature (K)
    Tc = params['Tc']  # Coolant temperature (K)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)
    
    # Unpack state vector
    C_A, C_B, T = y
    
    # Calculate rate constant k(T) using Arrhenius equation
    k_T = k0 * np.exp(-Ea / (R * T))
    
    # Material balance for species A: dC_A/dt = F*(CAin - C_A)/V - k_T*C_A
    dC_A_dt = F * (CAin - C_A) / V - k_T * C_A
    
    # Material balance for species B: dC_B/dt = F*(CBin - C_B)/V + k_T*C_A
    dC_B_dt = F * (CBin - C_B) / V + k_T * C_A
    
    # Energy balance: dT/dt = (-dHr*k_T*C_A + UA*rho*Cp*(Tc - T)) / (rho*V*Cp)
    dT_dt = (-dHr * k_T * C_A + UA * rho * Cp * (Tc - T)) / (rho * V * Cp)
    
    # Return the derivatives as a list
    return [dC_A_dt, dC_B_dt, dT_dt]
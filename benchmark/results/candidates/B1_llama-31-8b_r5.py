import numpy as np

def rhs(t, y, params):
    # Assume constant liquid density rho and heat capacity Cp
    rho = params['rho']
    Cp = params['Cp']

    # Unpack state vector y
    CA, CB, T = y
    
    # Unpack parameters from dictionary
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # liquid volume (m^3)
    k0 = params['k0']
    Ea = params['Ea']
    R = params['R']
    dHr = params['dHr']
    
    # Unpack coolant temperature and inlet concentrations
    Tc = params['Tc']
    CAin = params['CAin']
    CBin = params['CBin']

    # Calculate reaction rate constant k(T)
    k = k0 * np.exp(-Ea / (R * T))

    # Calculate reaction rates rA and rB
    rA = -k * CA  # mol/m^3/s
    rB = k * CA  # mol/m^3/s

    # Calculate heat generation rate q_dot
    q_dot = F * dHr / V + rA * dHr  # W/m^3

    # Calculate temperature derivative dT/dt
    dTdt = (F * rho * Cp * Tc / (rho * Cp * V) + q_dot / (rho * Cp))  # K/s

    # Calculate concentration derivatives dCA/dt and dCB/dt
    dCAdt = -rA  # mol/m^3/s
    dCBdt = rB  # mol/m^3/s

    return [dCAdt, dCBdt, dTdt]
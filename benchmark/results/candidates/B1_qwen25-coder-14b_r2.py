import numpy as np

def rhs(t, y, params):
    # Unpack parameters from the dictionary
    F = params['F']       # Feed flow rate (m^3/s)
    V = params['V']       # Reactor volume (m^3)
    k0 = params['k0']     # Pre-exponential factor (1/s)
    Ea = params['Ea']     # Activation energy (J/mol)
    R = params['R']       # Gas constant (J/(mol*K))
    dHr = params['dHr']   # Reaction enthalpy (J/mol, negative for exothermic)
    rho = params['rho']   # Liquid density (kg/m^3)
    Cp = params['Cp']     # Heat capacity (J/(kg*K))
    UA = params['UA']     # Overall heat transfer coefficient (W/(m^2*K))
    Tin = params['Tin']   # Inlet temperature (K)
    Tc = params['Tc']     # Coolant temperature (K)
    CAin = params['CAin'] # Inlet concentration of A (mol/m^3)
    CBin = params['CBin'] # Inlet concentration of B (mol/m^3)

    # Unpack state vector
    C_A, C_B, T = y

    # Calculate the Arrhenius rate constant
    k = k0 * np.exp(-Ea / (R * T))

    # Material balance for species A and B
    dCAdt = F/V * (CAin - C_A) - k * C_A  # Rate of change of concentration of A
    dCBdt = F/V * (CBin - C_B) + k * C_A   # Rate of change of concentration of B

    # Energy balance for the reactor
    dTdt = (F/V * (Tin - T) - UA / (rho * Cp * V) * (T - Tc) - dHr * F/V * C_A) / rho / Cp

    return [dCAdt, dCBdt, dTdt]
import numpy as np

def rhs(t, y, params):
    # State vector: [C_A, C_B, T]
    
    CA, CB, T = y
    
    F, V, k0, Ea, R, dHr, rho, Cp, UA, Tin, Tc, CAin, CBin = params.values()
    
    # Calculate reaction rate
    k = k0 * np.exp(-Ea/(R*T))  # Arrhenius rate constant
    
    # Assume perfect mixing and constant liquid density
    dCAdt = (F/V) * (CAin - CA) - k * CA  # Material balance for A
    dCBdt = (F/V) * CBin + k * CA  # Material balance for B
    
    # Heat balance: assume negligible heat transfer through the reactor walls
    dTdt = (F/V) * (Tin - T) + dHr * k * CA / rho / Cp - UA / (rho * V * Cp) * (T - Tc)
    
    return [dCAdt, dCBdt, dTdt]
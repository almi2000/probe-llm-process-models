import numpy as np

def rhs(t, y, params):
    # Constants and given parameters
    F, V, k1, k2, k3, CAin, CBin, CCin, CDin = params.values()
    
    # Inlet flow rates (mol/s)
    FA_in = F * CAin  # Species A
    FB_in = F * CBin  # Species B
    FC_in = F * CCin  # Species C
    FD_in = F * CDin  # Species D
    
    # Concentrations in the reactor at time t (mol/m^3)
    CA, CB, CC, CD = y
    
    # Rates of reactions
    r1 = k1 * CA  # A -> B
    r2 = k2 * CB  # B -> C
    r3 = k3 * (CA ** 2)  # 2A -> D
    
    # Material balance for each species
    dCA_dt = FA_in - r1 - r3  # A
    dB_dt = FB_in - r1 + r2  # B
    dCC_dt = FC_in - r2  # C
    dCD_dt = FD_in - r3  # D
    
    return np.array([dCA_dt, dB_dt, dCC_dt, dCD_dt])  # Return the time derivative of each species
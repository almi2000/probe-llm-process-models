import numpy as np

def rhs(t, y, params):
    # Assuming constant liquid density and no change in total molar flow rate
    F = params['F']
    
    CAin, CBin, CCin, CDin = params['CAin'], params['CBin'], params['CCin'], params['CDin']
    
    k1, k2, k3 = params['k1'], params['k2'], params['k3']
    V = params['V']
    
    CA, CB, CC, CD = y
    
    # Calculate reaction rates
    r1 = k1 * CA  # First-order rate for A -> B
    r2 = k2 * CB  # First-order rate for B -> C
    r3 = k3 * (CA ** 2)  # Second-order rate for 2A -> D
    
    # Calculate net molar flow rates of each species into the reactor
    dCAdt = (F * CAin - F * CA - V * r1) / V
    dCBdt = (F * CBin + F * CA - F * CB - V * r2) / V
    dCCdt = (F * CCin + F * CB - F * CC - V * r3) / V
    dCDdt = (F * CDin + 0.5 * V * r3) / V
    
    return [dCAdt, dCBdt, dCCdt, dCDdt]
import numpy as np

def rhs(t, y, params):
    # Assuming constant density and isothermal conditions
    CA, CB, CC, CD = y
    
    F, V, k1, k2, k3, CAin, CBin, CCin, CDin = params.values()
    
    # Calculate reaction rates
    r1 = k1 * CA  # First-order rate for A -> B
    r2 = k2 * CB  # First-order rate for B -> C
    r3 = k3 * np.power(CA, 2)  # Second-order rate for 2A -> D
    
    # Calculate net reaction rates
    dCA_dt = -r1 - 2*r3 + (F/V)*(CAin - CA)  # Species A balance equation
    dCB_dt = r1 - r2 + (F/V)*(CBin - CB)  # Species B balance equation
    dCC_dt = r2 + (F/V)*(CCin - CC)  # Species C balance equation
    dCD_dt = r3 + (F/V)*(CDin - CD)  # Species D balance equation
    
    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]
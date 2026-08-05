import numpy as np

def rhs(t, y, params):
    # assume constant liquid density (rho) and volumetric flow rate F
    C_A, C_B, C_C, C_D = y
    
    # unpack parameters from dict
    F, V, k1, k2, k3, CAin, CBin, CCin, CDin = params['F'], params['V'], params['k1'], params['k2'], params['k3'], params['CAin'], params['CBin'], params['CCin'], params['CDin']
    
    # calculate reaction rates
    r1 = k1 * C_A  # first-order rate for A -> B
    r2 = k2 * C_B  # first-order rate for B -> C
    r3 = k3 * C_A**2  # second-order rate for 2A -> D
    
    # calculate reaction rates per unit volume (mol/m^3/s)
    r1_vol = r1 / V  # A -> B
    r2_vol = r2 / V  # B -> C
    r3_vol = r3 / V  # 2A -> D
    
    # calculate net accumulation rates for each species
    dC_A_dt = -r1_vol + (CAin * F) / V  # A: rate of change due to reaction and feed
    dC_B_dt = r1_vol - r2_vol + (CBin * F) / V  # B: rate of change due to reaction, feed and product of A -> B
    dC_C_dt = r2_vol + (CCin * F) / V  # C: rate of change due to reaction and feed
    dC_D_dt = r3_vol + (CDin * F) / V  # D: rate of change due to reaction and feed
    
    return [dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt]
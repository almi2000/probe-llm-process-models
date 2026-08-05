import numpy as np
from scipy.integrate import solve_ivp

def rhs(t, y, params):
    """
    Right-hand side of the differential equations for a CSTR with three irreversible reactions.

    Parameters:
    t (float): time
    y (array float): state vector [C_A, C_B, C_C, C_D]
    params (dict): parameters F, V, k1, k2, k3, CAin, CBin, CCin, CDin

    Returns:
    dydt (array float): derivative of the state vector
    """
    
    # Get parameters from dictionary
    F, V, k1, k2, k3, CAin, CBin, CCin, CDin = params.values()
    
    # Calculate volumetric flow rate per unit volume
    F_per_V = F / V
    
    # Calculate outlet concentrations (assuming perfect mixing)
    CAout, CBout, CCout, CDout = y
    
    # Calculate rates of reactions
    r1 = k1 * CAout  # first-order reaction A -> B
    r2 = k2 * CBout  # first-order reaction B -> C
    r3 = k3 * (CAout ** 2) / V  # second-order reaction 2A -> D
    
    # Calculate rates of species transport into the reactor
    CAin_out = CAout - F_per_V * CAin
    CBin_out = CBout - F_per_V * CBin
    CCin_out = CCout - F_per_V * CCin
    CDin_out = CDout - F_per_V * CDin
    
    # Calculate net rates of species formation or destruction
    dCAdt = r1 + CAin_out
    dBdt = r2 + CBin_out
    dCCdt = r3 + CCin_out
    dCDdt = -r3 + CDin_out
    
    return np.array([dCAdt, dBdt, dCCdt, dCDdt])
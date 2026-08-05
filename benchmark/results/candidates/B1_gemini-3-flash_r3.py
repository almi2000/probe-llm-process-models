import numpy as np

def rhs(t, y, params):
    """
    Dynamic model of a CSTR with an exothermic first-order reaction A -> B.
    
    Assumptions:
    1. Perfectly mixed reactor (CSTR) with constant liquid volume V.
    2. Constant liquid density (rho) and heat capacity (Cp).
    3. Irreversible first-order reaction kinetics (Arrhenius).
    4. Negligible shaft work, potential/kinetic energy changes, and heat of mixing.
    5. Constant overall heat transfer coefficient (UA) and coolant temperature (Tc).
    """
    # Unpack state vector
    CA, CB, T = y
    
    # Extract parameters from dict
    F = params['F']
    V = params['V']
    k0 = params['k0']
    Ea = params['Ea']
    R = params['R']
    dHr = params['dHr']
    rho = params['rho']
    Cp = params['Cp']
    UA = params['UA']
    Tin = params['Tin']
    Tc = params['Tc']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Arrhenius rate constant calculation
    k = k0 * np.exp(-Ea / (R * T))
    
    # Reaction rate per unit volume: r = k * CA
    # Component mass balances
    dCAdt = (F / V) * (CAin - CA) - k * CA
    dCBdt = (F / V) * (CBin - CB) + k * CA
    
    # Energy balance
    # Accumulation = Flow_In - Flow_Out + Generation_by_Reaction - Removal_by_Cooling
    # rho*Cp*V * dT/dt = F*rho*Cp*(Tin - T) + (-dHr)*V*k*CA - UA*(T - Tc)
    dTdt = (F / V) * (Tin - T) \
           - (dHr * k * CA) / (rho * Cp) \
           - (UA * (T - Tc)) / (V * rho * Cp)
    
    return [dCAdt, dCBdt, dTdt]
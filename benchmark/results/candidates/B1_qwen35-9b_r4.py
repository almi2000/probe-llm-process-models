import numpy as np

def rhs(t, y, params):
    """
    RHS function for CSTR with exothermic first-order reaction A -> B
    
    State vector: y = [CA, CB, T] (mol/m^3, mol/m^3, K)
    
    Assumptions:
    1. Perfect mixing (CSTR assumption - outlet concentrations equal to reactor contents)
    2. Constant liquid density rho and heat capacity Cp
    3. First-order irreversible reaction A -> B with Arrhenius kinetics
    4. Jacket coolant temperature Tc is constant
    5. No accumulation of species in jacket (jacket dynamics neglected)
    6. Reaction enthalpy dHr is negative for exothermic reactions
    """
    CA = y[0]
    CB = y[1]
    T = y[2]
    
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
    
    # Arrhenius rate constant (k in 1/s)
    k = k0 * np.exp(-Ea / (R * T))
    
    # Mass balance for A: accumulation = inlet - outlet - reaction consumption
    dCA_dt = (F/V)*(CAin - CA) - k*CA
    
    # Mass balance for B: accumulation = inlet - outlet + reaction production
    dCB_dt = (F/V)*(CBin - CB) + k*CA
    
    # Energy balance: accumulation = inlet enthalpy - outlet enthalpy + heat of reaction - cooling
    dT_dt = (F/(rho*V))*(Tin - T) + (-dHr/(rho*Cp))*k*CA - (UA/(rho*Cp*V))*(T - Tc)
    
    return [dCA_dt, dCB_dt, dT_dt]
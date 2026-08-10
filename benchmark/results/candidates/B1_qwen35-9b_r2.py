import math

def rhs(t, y, params):
    """
    Right-hand side function for CSTR dynamics (A -> B).
    
    State vector y = [C_A, C_B, T] (mol/m^3, mol/m^3, K).
    
    Assumptions:
    - Constant liquid volume V (incompressible).
    - Constant density rho and heat capacity Cp.
    - Perfect mixing (CSTR).
    - Irreversible first-order reaction A -> B.
    - Heat transfer coefficient UA is constant.
    """
    # Unpack state variables
    CA = y[0]
    CB = y[1]
    T = y[2]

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

    # Calculate rate constant using Arrhenius equation
    k = k0 * math.exp(-Ea / (R * T))

    # Reaction rate rA = -dCA/dt_reaction (mol/m^3/s)
    rA = k * CA

    # Mass balance for A: Accumulation = Inflow - Outflow - Consumption
    dCA_dt = (F / V) * (CAin - CA) - rA

    # Mass balance for B: Accumulation = Inflow - Outflow + Production
    dCB_dt = (F / V) * (CBin - CB) + rA

    # Energy balance: Accumulation = Enthalpy In - Enthalpy Out + Heat Generation - Heat Loss
    # Heat generation term uses -dHr because dHr is negative for exothermic reaction.
    dT_dt = (F / V) * (Tin - T) + (-dHr / (rho * Cp)) * rA - (UA / (V * rho * Cp)) * (T - Tc)

    return [dCA_dt, dCB_dt, dT_dt]
import math

def rhs(t, y, params):
    """
    Right-hand side function for CSTR dynamic simulation with exothermic reaction A -> B.
    
    State vector y = [CA, CB, T] (mol/m^3, mol/m^3, K).
    
    Assumptions:
    - Constant density (rho) and heat capacity (Cp).
    - Perfect mixing (CSTR model).
    - First-order irreversible reaction kinetics.
    - Arrhenius temperature dependence for rate constant.
    - Constant coolant temperature (Tc).
    - Incompressible liquid flow (constant volumetric flow F).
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

    # Calculate rate constant k(T) using Arrhenius equation
    k = k0 * math.exp(-Ea / (R * T))

    # Reaction rate r_A (mol/m^3/s) for A -> B
    r_A = k * CA

    # Mass balance for Species A: dCA/dt = (F/V)*(CAin - CA) - r_A
    dCA_dt = (F / V) * (CAin - CA) - r_A

    # Mass balance for Species B: dCB/dt = (F/V)*(CBin - CB) + r_A
    dCB_dt = (F / V) * (CBin - CB) + r_A

    # Energy balance: dT/dt = 
    #   (F/V)*(Tin - T)  [Enthalpy change due to flow]
    # + (-dHr)/(rho*Cp)*r_A  [Heat generation from reaction, dHr is negative for exothermic]
    # - UA/(rho*Cp*V)*(T - Tc)  [Heat removal by cooling jacket]
    dT_dt = (F / V) * (Tin - T) + (-dHr / (rho * Cp)) * r_A - (UA / (rho * Cp * V)) * (T - Tc)

    return [dCA_dt, dCB_dt, dT_dt]
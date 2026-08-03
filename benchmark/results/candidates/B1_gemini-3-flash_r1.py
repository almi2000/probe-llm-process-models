def rhs(t, y, params):
    import math
    # Assumptions:
    # 1. Perfectly mixed CSTR with constant liquid volume V and constant density rho.
    # 2. Irreversible first-order reaction A -> B with Arrhenius kinetics k(T).
    # 3. Constant specific heat capacity Cp and reaction enthalpy dHr.
    # 4. Heat transfer via jacket with overall coefficient UA and constant coolant temperature Tc.
    # 5. Negligible shaft work, potential/kinetic energy changes, and heat of mixing.
    
    CA, CB, T = y
    
    # Arrhenius rate constant: k(T) = k0 * exp(-Ea / (R * T))
    k = params['k0'] * math.exp(-params['Ea'] / (params['R'] * T))
    
    # Reaction rate (mol/m^3/s)
    r = k * CA
    
    # Mass balance for species A: dCA/dt = (F/V)*(CAin - CA) - r
    dCAdt = (params['F'] / params['V']) * (params['CAin'] - CA) - r
    
    # Mass balance for species B: dCB/dt = (F/V)*(CBin - CB) + r
    dCBdt = (params['F'] / params['V']) * (params['CBin'] - CB) + r
    
    # Energy balance: dT/dt = (Convection) + (Reaction Heat) - (Cooling)
    # Term 1: (F/V)*(Tin - T)
    # Term 2: - (dHr * r) / (rho * Cp) [Note: dHr < 0 for exothermic reactions]
    # Term 3: - (UA * (T - Tc)) / (rho * V * Cp)
    dTdt = (params['F'] / params['V']) * (params['Tin'] - T) \
           - (params['dHr'] * r) / (params['rho'] * params['Cp']) \
           - (params['UA'] * (T - params['Tc'])) / (params['rho'] * params['V'] * params['Cp'])
    
    return [dCAdt, dCBdt, dTdt]
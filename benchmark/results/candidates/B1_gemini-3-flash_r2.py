def rhs(t, y, params):
    import math
    # Assumptions:
    # 1. Perfectly mixed CSTR with constant liquid volume V and constant density rho.
    # 2. Irreversible first-order reaction A -> B with Arrhenius kinetics k(T).
    # 3. Constant specific heat capacity Cp and constant reaction enthalpy dHr.
    # 4. Heat transfer occurs via a cooling jacket with constant coolant temperature Tc.
    # 5. Negligible shaft work, potential energy, and kinetic energy changes.

    CA, CB, T = y

    # Extract parameters from the params dictionary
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

    # Arrhenius rate constant and reaction rate
    k = k0 * math.exp(-Ea / (R * T))
    r = k * CA

    # Mass balances: dC/dt = (F/V)*(Cin - C) + Generation
    dCAdt = (F / V) * (CAin - CA) - r
    dCBdt = (F / V) * (CBin - CB) + r

    # Energy balance: dT/dt = (F/V)*(Tin - T) + (Heat Generation) - (Heat Removal)
    # Heat generation rate per unit volume: (-dHr * r)
    # Heat removal rate per unit volume: UA * (T - Tc) / V
    # Dividing the total energy balance by (V * rho * Cp) yields:
    dTdt = (F / V) * (Tin - T) + (-dHr * r) / (rho * Cp) - (UA * (T - Tc)) / (V * rho * Cp)

    return [dCAdt, dCBdt, dTdt]
def rhs(t, y, params):
    # State vector: y = [C_A, C_B, T]
    C_A, C_B, T = y
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # reactor volume (m^3)
    k0 = params['k0']  # pre-exponential factor (s^-1)
    Ea = params['Ea']  # activation energy (J/mol)
    R = params['R']  # gas constant (J/mol/K)
    dHr = params['dHr']  # reaction enthalpy (J/mol, negative for exothermic)
    rho = params['rho']  # liquid density (kg/m^3)
    Cp = params['Cp']  # heat capacity (J/kg/K)
    UA = params['UA']  # overall heat transfer coefficient (W/K/m^2)
    Tin = params['Tin']  # inlet temperature (K)
    Tc = params['Tc']  # coolant temperature (K)
    CAin = params['CAin']  # inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of B (mol/m^3)

    # Reaction rate: first-order, irreversible A -> B
    k = k0 * np.exp(-Ea / (R * T))  # Arrhenius rate constant (s^-1)
    r_A = k * C_A  # reaction rate (mol/m^3/s)

    # Material balance for A
    dC_A_dt = (F * CAin - F * C_A - V * r_A) / V

    # Material balance for B
    dC_B_dt = (F * CBin - F * C_B + V * r_A) / V

    # Energy balance (assuming constant density and heat capacity)
    # Heat generated: -dHr * r_A * V (exothermic => negative dHr => positive heat generated)
    # Heat removed: UA * (T - Tc) * V (heat transfer rate)
    # Energy balance: rho * Cp * V * dT/dt = -dHr * r_A * V + UA * (T - Tc)
    dT_dt = (-dHr * r_A + UA * (T - Tc)) / (rho * Cp * V)

    return [dC_A_dt, dC_B_dt, dT_dt]
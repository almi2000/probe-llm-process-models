def rhs(t, y, params):
    # State vector: y = [C_A, C_B, T]
    C_A, C_B, T = y
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # reactor volume (m^3)
    k0 = params['k0']  # pre-exponential factor (s^-1)
    Ea = params['Ea']  # activation energy (J/mol)
    R = params['R']  # gas constant (J/mol·K)
    dHr = params['dHr']  # reaction enthalpy (J/mol, negative for exothermic)
    rho = params['rho']  # liquid density (kg/m^3)
    Cp = params['Cp']  # heat capacity (J/kg·K)
    UA = params['UA']  # overall heat transfer coefficient (W/K)
    Tin = params['Tin']  # inlet temperature (K)
    Tc = params['Tc']  # coolant temperature (K)
    CAin = params['CAin']  # inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of B (mol/m^3)

    # Reaction rate: first-order, irreversible A -> B
    k = k0 * np.exp(-Ea / (R * T))  # Arrhenius rate constant (s^-1)
    r = k * C_A  # reaction rate (mol/m^3·s)

    # Material balance for A: d(C_A)/dt = (F*CAin - F*C_A - V*r)/V
    dC_A_dt = (F * CAin - F * C_A - V * r) / V

    # Material balance for B: d(C_B)/dt = (F*CBin - F*C_B + V*r)/V
    dC_B_dt = (F * CBin - F * C_B + V * r) / V

    # Energy balance: dT/dt = [F*rho*Cp*(Tin - T) + UA*(Tc - T) + V*r*dHr] / (rho*Cp*V)
    # Note: The sign of dHr is handled correctly (negative for exothermic)
    dT_dt = (F * rho * Cp * (Tin - T) + UA * (Tc - T) + V * r * dHr) / (rho * Cp * V)

    return [dC_A_dt, dC_B_dt, dT_dt]
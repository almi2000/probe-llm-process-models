def rhs(t, y, params):
    # Constants and input parameters
    F = params['F']
    V = params['V']
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']

    # Density is assumed to be constant and equal to 1000 kg/m^3 (water at room temperature)
    rho = 1000

    # Inlet flow rates
    FA = F * CAin / rho
    FB = F * CBin / rho
    FC = F * CCin / rho
    FD = F * CDin / rho

    # Volume of the reactor is constant and equal to V m^3
    dV_dt = 0

    # Concentrations in mol/m^3
    CA, CB, CC, CD = y

    # Rates of reaction
    r1 = k1 * CA
    r2 = k2 * CB
    r3 = k3 * (CA ** 2)

    # Material balances
    dCA_dt = FA - F * CA / V + r1 - r3
    dB_dt = FB - F * CB / V + r2
    dCC_dt = FC - F * CC / V
    dCD_dt = FD + 0.5 * k3 * (CA ** 2) - F * CD / V

    # Return the rates of change as a vector
    return [dCA_dt, dB_dt, dCC_dt, dCD_dt]
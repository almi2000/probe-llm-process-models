import numpy as np

def rhs(t, y, params):
    # Unpack parameters from dict
    F = params['F']
    V = params['V']
    k0 = params['k0']
    Ea = params['Ea']
    R = params['R']
    dHr = params['dHr']  # Enthalpy of reaction (J/mol), negative for exothermic
    rho = params['rho']
    Cp = params['Cp']
    UA = params['UA']
    Tin = params['Tin']
    Tc = params['Tc']
    CAin = params['CAin']
    CBin = params['CBin']

    # State variables (mol/m^3, mol/m^3, K)
    CA = y[0]
    CB = y[1]
    T = y[2]

    # Assumptions:
    # 1. Constant density (rho) and heat capacity (Cp).
    # 2. Perfect mixing (CSTR assumption).
    # 3. Isothermal coolant temperature (Tc).
    # 4. Negligible pressure drop effects on volumetric flow/concentration.
    # 5. Heat capacities of reactants/products are lumped into Cp and dHr is constant.

    # Calculate rate constant k(T) using Arrhenius equation
    k = k0 * np.exp(-Ea / (R * T))

    # Volumetric flow rate per volume (inverse residence time)
    F_over_V = F / V

    # Reaction rate for A consumption (-r_A) and B production (r_B)
    rA_rate = k * CA  # mol/m^3/s

    # Mass balance for A: Accumulation = In - Out + Generation
    dCA_dt = F_over_V * (CAin - CA) - rA_rate

    # Mass balance for B: Accumulation = In - Out + Generation
    dCB_dt = F_over_V * (CBin - CB) + rA_rate

    # Energy balance: rho*V*Cp*dT/dt = Flow Enthalpy Change + Reaction Heat + Cooling
    # Rearranged for dT/dt:
    # Term 1: Convective heat loss/gain with feed
    term_flow = F_over_V * (Tin - T)
    # Term 2: Heat generation from reaction (-dHr is positive for exothermic)
    term_rxn = (-dHr / (rho * Cp)) * rA_rate
    # Term 3: Heat removal via jacket
    term_cooling = (UA / (rho * V * Cp)) * (Tc - T)

    dT_dt = term_flow + term_rxn + term_cooling

    return [dCA_dt, dCB_dt, dT_dt]
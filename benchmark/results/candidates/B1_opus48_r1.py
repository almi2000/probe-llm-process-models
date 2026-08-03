def rhs(t, y, params):
    import numpy as np
    # State vector: y = [C_A, C_B, T]  (mol/m^3, mol/m^3, K)
    C_A, C_B, T = y

    F    = params['F']     # volumetric flow rate [m^3/s]
    V    = params['V']     # constant liquid volume [m^3]
    k0   = params['k0']    # Arrhenius pre-exponential factor [1/s]
    Ea   = params['Ea']    # activation energy [J/mol]
    R    = params['R']     # gas constant [J/(mol*K)]
    dHr  = params['dHr']   # reaction enthalpy [J/mol] (negative for exothermic)
    rho  = params['rho']   # liquid density [kg/m^3]
    Cp   = params['Cp']    # specific heat capacity [J/(kg*K)]
    UA   = params['UA']    # overall heat-transfer coeff x area [W/K]
    Tin  = params['Tin']   # feed temperature [K]
    Tc   = params['Tc']    # coolant (jacket) temperature [K]
    CAin = params['CAin']  # feed concentration of A [mol/m^3]
    CBin = params['CBin']  # feed concentration of B [mol/m^3]

    # Assumptions:
    # - Constant liquid volume V => inlet volumetric flow = outlet volumetric flow = F.
    # - Perfectly mixed: outlet stream concentrations/temperature equal reactor contents.
    # - Single irreversible first-order reaction A -> B; rate r = k(T)*C_A.
    # - rho and Cp constant and equal for feed and contents.
    # - Jacket lumped as UA*(T - Tc): positive when reactor hotter than coolant => cooling.

    import math
    k = k0 * math.exp(-Ea / (R * T))
    r = k * C_A  # reaction rate [mol/(m^3*s)]

    dCA_dt = F / V * (CAin - C_A) - r
    dCB_dt = F / V * (CBin - C_B) + r

    # rho*Cp*V*dT/dt = F*rho*Cp*(Tin - T) + (-dHr)*r*V - UA*(T - Tc)
    dT_dt = (F / V * (Tin - T)
             + (-dHr) * r / (rho * Cp)
             - UA * (T - Tc) / (rho * Cp * V))

    return [dCA_dt, dCB_dt, dT_dt]

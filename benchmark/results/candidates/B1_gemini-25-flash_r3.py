import numpy as np

def rhs(t, y, params):
    # State variables
    C_A = y[0]
    C_B = y[1]
    T = y[2]

    # Parameters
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

    # Assumptions:
    # 1. Constant liquid volume V.
    # 2. Perfectly mixed CSTR (outlet concentrations and temperature are the same as inside the reactor).
    # 3. Constant liquid density rho and heat capacity Cp.
    # 4. Irreversible first-order reaction A -> B.
    # 5. Exothermic reaction with constant reaction enthalpy dHr (negative for exothermic).

    # Calculate reaction rate constant using Arrhenius equation
    k_T = k0 * np.exp(-Ea / (R * T))

    # Calculate reaction rate (consumption of A, production of B)
    # The rate is based on the concentration of A. Ensure C_A is non-negative for physical realism.
    rate_A = k_T * max(0, C_A) 

    # Mass balance for species A
    # dCA/dt = (In - Out)/V - Consumption_Rate
    dCA_dt = (F / V) * (CAin - C_A) - rate_A

    # Mass balance for species B
    # dCB/dt = (In - Out)/V + Production_Rate
    # Stoichiometry A -> B implies 1 mole of B produced for 1 mole of A consumed.
    dCB_dt = (F / V) * (CBin - C_B) + rate_A

    # Energy balance
    # dT/dt = (In - Out)/V + (Heat_Generation_from_Reaction - Heat_Removal_to_Jacket) / (V * rho * Cp)
    # Heat generation: V * (-dHr) * rate_A. Note: dHr is negative for exothermic, so -dHr is positive.
    # Heat removal: UA * (T - Tc)
    dT_dt = (F / V) * (Tin - T) + ((-dHr) * rate_A) / (rho * Cp) - (UA * (T - Tc)) / (V * rho * Cp)

    return [dCA_dt, dCB_dt, dT_dt]
import numpy as np

def rhs(t, y, params):
    """
    Calculates the right-hand side of the ODEs for a CSTR.

    Assumptions:
    1.  Constant liquid volume V.
    2.  Perfectly mixed CSTR (outlet concentrations and temperature are the same as inside).
    3.  Constant liquid density rho and heat capacity Cp.
    4.  Irreversible first-order reaction A -> B.
    5.  Arrhenius rate constant k(T) = k0 * exp(-Ea/(R*T)).
    6.  Exothermic reaction with constant enthalpy dHr (negative value for exothermic).
    7.  Cooling through a jacket with overall heat transfer coefficient*area UA at coolant temperature Tc.

    Parameters:
        t (float): Current time (s). Not explicitly used in the ODEs but required by solve_ivp.
        y (list or np.array): State vector [C_A, C_B, T]
                              C_A: Concentration of species A (mol/m^3)
                              C_B: Concentration of species B (mol/m^3)
                              T: Temperature (K)
        params (dict): Dictionary of parameters with the following keys (SI units):
                       F: Volumetric flow rate (m^3/s)
                       V: Reactor volume (m^3)
                       k0: Arrhenius pre-exponential factor (1/s)
                       Ea: Activation energy (J/mol)
                       R: Ideal gas constant (J/(mol*K))
                       dHr: Enthalpy of reaction (J/mol, negative for exothermic)
                       rho: Liquid density (kg/m^3)
                       Cp: Liquid heat capacity (J/(kg*K))
                       UA: Overall heat transfer coefficient * area (W/K)
                       Tin: Inlet temperature (K)
                       Tc: Coolant temperature (K)
                       CAin: Inlet concentration of A (mol/m^3)
                       CBin: Inlet concentration of B (mol/m^3)

    Returns:
        list: Derivatives [dCA_dt, dCB_dt, dT_dt]
    """

    # Unpack state variables
    C_A, C_B, T = y

    # Unpack parameters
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

    # Calculate reaction rate constant k using Arrhenius equation
    k = k0 * np.exp(-Ea / (R * T))

    # Calculate reaction rate for species A (consumption rate)
    # For first-order reaction A -> B, rate of consumption of A is k * C_A
    # r_A in mass balance equations refers to generation rate, so it's -k*C_A
    reaction_rate_A = -k * C_A  # mol/(m^3*s)

    # 1. Mass Balance for Species A: dCA/dt = (F/V)*(CAin - CA) + r_A
    dCA_dt = (F / V) * (CAin - C_A) + reaction_rate_A

    # 2. Mass Balance for Species B: dCB/dt = (F/V)*(CBin - CB) + r_B
    # For A -> B, r_B = -r_A = k * C_A
    reaction_rate_B = k * C_A  # mol/(m^3*s)
    dCB_dt = (F / V) * (CBin - C_B) + reaction_rate_B

    # 3. Energy Balance: dT/dt = (F/V)*(Tin - T) + (Heat_Generation_Rate / (rho*Cp)) - (Heat_Loss_Rate / (V*rho*Cp))
    # Heat generation from reaction (per unit volume): (-dHr) * (rate of consumption of A)
    # Note: dHr is negative for exothermic reactions, so -dHr is positive.
    heat_generation_per_volume = (-dHr) * (k * C_A) # W/m^3

    # Heat loss to jacket: UA * (T - Tc) (W)

    dT_dt = (F / V) * (Tin - T) + \
            (heat_generation_per_volume / (rho * Cp)) - \
            (UA * (T - Tc) / (V * rho * Cp))

    return [dCA_dt, dCB_dt, dT_dt]
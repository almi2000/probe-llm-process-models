import numpy as np

def rhs(t, y, params):
    """
    Calculates the right-hand side of the ODEs for a CSTR.

    Assumptions:
    1.  Perfectly mixed CSTR: Concentrations and temperature are uniform throughout the reactor
        and equal to the outlet conditions.
    2.  Constant liquid volume V.
    3.  Constant liquid density rho and heat capacity Cp.
    4.  Irreversible first-order reaction A -> B: Rate = k(T) * C_A.
    5.  Arrhenius temperature dependence for the rate constant k(T).
    6.  Constant coolant temperature Tc and overall heat transfer coefficient UA.
    7.  Negligible shaft work and potential/kinetic energy changes in the energy balance.
    """
    # State variables
    C_A, C_B, T = y

    # Parameters (read from the params dictionary)
    F = params['F']        # Volumetric flow rate (m^3/s)
    V = params['V']        # Reactor volume (m^3)
    k0 = params['k0']      # Arrhenius pre-exponential factor (1/s)
    Ea = params['Ea']      # Activation energy (J/mol)
    R = params['R']        # Ideal gas constant (J/mol/K)
    dHr = params['dHr']    # Enthalpy of reaction (J/mol) - negative for exothermic
    rho = params['rho']    # Liquid density (kg/m^3)
    Cp = params['Cp']      # Liquid heat capacity (J/kg/K)
    UA = params['UA']      # Overall heat transfer coefficient * Area (W/K)
    Tin = params['Tin']    # Inlet temperature (K)
    Tc = params['Tc']      # Coolant temperature (K)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)

    # Calculate the temperature-dependent reaction rate constant
    k_T = k0 * np.exp(-Ea / (R * T))

    # Calculate the reaction rate for species A (consumption rate)
    # r = k(T) * C_A (mol/m^3/s)
    r_A = k_T * C_A

    # --- Differential Equations ---

    # 1. Mass balance for species A (mol/m^3/s)
    # V * dCA/dt = F * CAin - F * C_A - V * r_A
    dCA_dt = (F / V) * (CAin - C_A) - r_A

    # 2. Mass balance for species B (mol/m^3/s)
    # For reaction A -> B, rate of formation of B is equal to rate of consumption of A.
    # V * dCB/dt = F * CBin - F * C_B + V * r_A
    dCB_dt = (F / V) * (CBin - C_B) + r_A

    # 3. Energy balance (K/s)
    # V * rho * Cp * dT/dt = F * rho * Cp * (Tin - T) + V * (-dHr) * r_A - UA * (T - Tc)
    # Note: dHr is negative for an exothermic reaction, so -dHr is positive,
    # representing heat generation.
    dT_dt = (F / V) * (Tin - T) + (-dHr * r_A) / (rho * Cp) - (UA * (T - Tc)) / (V * rho * Cp)

    return [dCA_dt, dCB_dt, dT_dt]
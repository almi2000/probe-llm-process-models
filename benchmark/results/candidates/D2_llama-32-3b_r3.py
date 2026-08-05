import numpy as np

def rhs(t, y, params):
    # Assume constant inlet concentrations and flow rates
    CAin, CBin, CCin, CDin = params['CAin'], params['CBin'], params['CCin'], params['CDin']
    F = params['F']

    # Calculate the volumetric flow rate of each species
    dC_Adt = -params['k1'] * y[0]  # First-order reaction A -> B
    dC_Bdt = params['k1'] * y[0] + params['k2'] * y[1]  # First-order reactions A -> B and B -> C
    dC_Cdt = params['k2'] * y[1]  # First-order reaction B -> C
    dC_Ddt = 2 * params['k3'] * y[0]**2  # Second-order reaction 2A -> D

    return np.array([dC_Adt, dC_Bdt, dC_Cdt, dC_Ddt])
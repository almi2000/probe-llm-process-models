import numpy as np

def rhs(t, y, params):
    # Assuming constant liquid density and isothermal conditions
    F = params['F']
    V = params['V']
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    k4 = params['k4']
    CAin, CBin, CCin, CDin, CEin = params['CAin'], params['CBin'], params['CCin'], params['CDin'], params['CEin']

    # Calculate net generation rates
    r1 = 2 * k1 * y[1]**2  # R1: 2 B -> C + 2 E
    r2 = k2 * y[0]  # R2: A   -> E
    r3 = k3 * y[1]  # R3: B   -> C + D
    r4 = k4 * y[1]  # R4: B   -> A + D

    # Species mole balances
    dCA_dt = (F * CAin - F * y[0]) / V - r2
    dCB_dt = (F * CBin - F * y[1]) / V - r1 - r3 - r4
    dCC_dt = (F * CCin + r1 + r3) / V
    dCD_dt = (F * CDin + r3 + r4) / V
    dCE_dt = (F * CEin + r2 + 2 * r1) / V

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]
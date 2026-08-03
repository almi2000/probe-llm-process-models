def rhs(t, y, params):
    # State vector: y = [CA1, CB1, CA2, CB2] in mol/m^3
    CA1, CB1, CA2, CB2 = y
    
    # Extract parameters
    F0 = params['F0']  # m^3/s
    R = params['R']    # m^3/s
    V1 = params['V1']  # m^3
    V2 = params['V2']  # m^3
    k = params['k']    # 1/s
    CA0 = params['CA0']  # mol/m^3
    CB0 = params['CB0']  # mol/m^3
    
    # Total volumetric flow rate into reactor 1: F0 + R (recycle back to mixing point)
    F1 = F0 + R
    # Flow rate out of reactor 1 (same as in, assuming no accumulation in mixing point)
    # Flow rate into reactor 2: from reactor 1 outlet
    F2 = F1  # since no other streams, and reactors are perfectly mixed
    
    # Reaction rate for A -> B (first-order, irreversible)
    # In each reactor, the rate of change of A is due to:
    #   - Inflow minus outflow (concentration difference)
    #   - Reaction consumption (k * CA)
    
    # Reactor 1:
    # d(CA1)/dt = (F1 * CA0 - F1 * CA1 + R * CA2 - F1 * CA1) / V1 + k * CA1
    # But note: the recycle stream R is drawn from reactor 2's outlet and returned to mixing point
    # So the inlet to reactor 1 is: F0 + R, with concentration CA0 + (R/V1)*CA1? No — wait!
    # Actually, the recycle stream is drawn from reactor 2's outlet and returned to the mixing point
    # ahead of reactor 1 — meaning the feed to reactor 1 is a mix of fresh feed (F0, CA0, CB0) and
    # the recycle stream (R, CA2, CB2). So the inlet concentration to reactor 1 is:
    # CA1_in = (F0 * CA0 + R * CA2) / F1
    # Similarly for CB1_in = (F0 * CB0 + R * CB2) / F1
    # But since we are tracking concentrations in the reactors, and the reactors are perfectly mixed,
    # the differential equations are:
    # d(CA1)/dt = (F1 * CA1_in - F1 * CA1 - k * CA1 * V1) / V1
    # Actually, standard CSTR design:
    # d(CA)/dt = (F_in * CA_in - F_out * CA - V * k * CA) / V
    # But F_in = F_out = F1 for reactor 1 (steady-state flow assumption for the mixing point)
    # So:
    # d(CA1)/dt = (F1 * CA1_in - F1 * CA1 - k * V1 * CA1) / V1
    # => d(CA1)/dt = CA1_in - CA1 - k * CA1
    # Similarly for CB1: d(CB1)/dt = CA1_in * k - k * CB1? No — CB is produced from A, so:
    # d(CB1)/dt = k * CA1 - (F1 * CB1 - F1 * CB1_in) / V1? Wait — let's derive properly.
    
    # Actually, the correct form for each CSTR is:
    # d(CA_i)/dt = (F_in * CA_in - F_out * CA_i - k * CA_i * V_i) / V_i
    # But since F_in = F_out = F_i for each reactor (steady-state flow), then:
    # d(CA_i)/dt = (CA_in - CA_i) * (F_i / V_i) - k * CA_i
    # Similarly for CB_i: d(CB_i)/dt = (CB_in - CB_i) * (F_i / V_i) + k * CA_i - k * CB_i? No —
    # CB is produced from A, so: d(CB_i)/dt = k * CA_i - (F_i / V_i) * CB_i + (F_i / V_i) * CB_in
    # But CB_in is not necessarily CB0 — it's the inlet concentration, which for reactor 1 is:
    # CB1_in = (F0 * CB0 + R * CB2) / F1
    # Similarly for CA1_in = (F0 * CA0 + R * CA2) / F1
    
    # However, note that the recycle stream R is drawn from reactor 2's outlet and returned to the mixing point
    # ahead of reactor 1 — meaning that the feed to reactor 1 is a mixture of fresh feed and recycle.
    # So the inlet to reactor 1 is: F0 + R, and the inlet concentration is:
    # CA1_in = (F0 * CA0 + R * CA2) / (F0 + R)
    # CB1_in = (F0 * CB0 + R * CB2) / (F0 + R)
    
    # But wait — the problem says: "a fresh feed ... is mixed with a recycle stream and enters reactor 1"
    # So the mixing occurs before reactor 1, and the inlet to reactor 1 is the mixed stream.
    # Therefore, the inlet concentration to reactor 1 is:
    # CA1_in = (F0 * CA0 + R * CA2) / (F0 + R)
    # CB1_in = (F0 * CB0 + R * CB2) / (F0 + R)
    
    # For reactor 1:
    CA1_in = (F0 * CA0 + R * CA2) / (F0 + R)
    CB1_in = (F0 * CB0 + R * CB2) / (F0 + R)
    
    # d(CA1)/dt = (F1 * CA1_in - F1 * CA1 - k * V1 * CA1) / V1
    # => d(CA1)/dt = (CA1_in - CA1) * (F1 / V1) - k * CA1
    dCA1_dt = (CA1_in - CA1) * (F0 + R) / V1 - k * CA1
    
    # d(CB1)/dt = (F1 * CB1_in - F1 * CB1 + k * V1 * CA1) / V1
    # => d(CB1)/dt = (CB1_in - CB1) * (F1 / V1) + k * CA1
    dCB1_dt = (CB1_in - CB1) * (F0 + R) / V1 + k * CA1
    
    # For reactor 2:
    # The inlet to reactor 2 is the outlet of reactor 1.
    # The outlet of reactor 2 is split: R goes to recycle, and (F1 - R) goes to product.
    # But since the recycle stream is drawn from reactor 2's outlet and returned to mixing point,
    # the flow rate into reactor 2 is F1 (same as out of reactor 1).
    # The outlet flow rate from reactor 2 is F1, but R is recycled back to mixing point, so
    # the product flow rate is F1 - R? No — the problem says: "the remainder of reactor 2's outlet is product"
    # But since the recycle stream is drawn from reactor 2's outlet and returned to mixing point,
    # the outlet from reactor 2 is split into R (recycle) and (F1 - R) (product). However, the flow rate
    # into reactor 2 is F1, and the flow rate out of reactor 2 is F1 (conservation of mass).
    # So the concentration at reactor 2's inlet is CA1, CB1.
    # The outlet concentration is CA2, CB2.
    # The recycle stream R is drawn from reactor 2's outlet, so the concentration in the recycle stream is CA2, CB2.
    # The product stream has flow rate F1 - R? But that would imply that the total flow rate out of reactor 2 is F1,
    # and the recycle stream is R, so the product stream is F1 - R? But that would mean the product stream
    # is not at the same concentration as the outlet — which contradicts the assumption of perfect mixing.
    # Actually, the problem says: "A recycle stream of volumetric flow rate R is drawn from reactor 2's outlet and returned to the mixing point ahead of reactor 1"
    # So the outlet from reactor 2 is split into R (recycle) and (F1 - R) (product). But since the reactors are perfectly mixed,
    # the outlet concentration is CA2, CB2. So the recycle stream has concentration CA2, CB2.
    # The product stream has flow rate F1 - R? But that would mean the total flow rate out of reactor 2 is F1,
    # and the recycle stream is R, so the product stream is F1 - R? But then the concentration in the product stream
    # would be CA2, CB2 — because it's drawn from the outlet. So the product stream has concentration CA2, CB2.
    # But then the flow rate into reactor 2 is F1, and the flow rate out of reactor 2 is F1 (conservation of mass).
    # So the recycle stream R is drawn from reactor 2's outlet, and returned to mixing point, so the net flow rate
    # into reactor 2 is F1, and the net flow rate out of reactor 2 is F1 (since the recycle stream is returned to mixing point,
    # not to reactor 2). So the outlet from reactor 2 is the product stream with flow rate F1 - R? That doesn't make sense.
    # Actually, the problem says: "the remainder of reactor 2's outlet is product" — so the product stream has flow rate F1 - R.
    # But then the total flow rate out of reactor 2 is F1 (product + recycle), so we must have:
    # F1 = (F1 - R) + R => F1 = F1 — that's fine.
    # So the flow rate into reactor 2 is F1, and the flow rate out of reactor 2 is F1 (product + recycle).
    # The product stream has flow rate F1 - R, and the recycle stream has flow rate R.
    # But since the reactors are perfectly mixed, the outlet concentration is CA2, CB2.
    # So the product stream has concentration CA2, CB2, and the recycle stream has concentration CA2, CB2.
    # Therefore, the inlet to reactor 2 is CA1, CB1 (from reactor 1 outlet), and the outlet is CA2, CB2.
    # The differential equations for reactor 2 are:
    # d(CA2)/dt = (F1 * CA1 - F1 * CA2 - k * V2 * CA2) / V2
    # => d(CA2)/dt = (CA1 - CA2) * (F1 / V2) - k * CA2
    dCA2_dt = (CA1 - CA2) * (F0 + R) / V2 - k * CA2
    
    # d(CB2)/dt = (F1 * CB1 - F1 * CB2 + k * V2 * CA2) / V2
    # => d(CB2)/dt = (CB1 - CB2) * (F1 / V2) + k * CA2
    dCB2_dt = (CB1 - CB2) * (F0 + R) / V2 + k * CA2
    
    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]
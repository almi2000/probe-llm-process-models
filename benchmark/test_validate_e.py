"""Validate-the-validator for E1 (procedurally generated reaction network)."""
from __future__ import annotations
import sys, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import validate
from run_candidate import PROBLEMS, load_module

e1 = load_module(PROBLEMS["E1"])
rows = []

def check(label, fn, expect_max):
    res = validate.evaluate(fn, e1)
    ok = res.score <= expect_max
    rows.append(ok)
    print(f"[{'OK ' if ok else 'XX '}] {label:32} score {res.score}/5 (<= {expect_max})  {res.error_classes}")

# reference must be perfect
res = validate.evaluate(e1.rhs, e1)
rows.append(res.score == 5)
print(f"[{'OK ' if res.score==5 else 'XX '}] {'E1 reference':32} score {res.score}/5 (== 5)  {res.error_classes}")

def base(t, y, p):
    C_A, C_B, C_C, C_D, C_E = y
    it = p["F"]/p["V"]; r1=p["k1"]*C_B*C_B; r2=p["k2"]*C_A; r3=p["k3"]*C_B; r4=p["k4"]*C_B
    return [it*(p["CAin"]-C_A)-r2+r4,
            it*(p["CBin"]-C_B)-2*r1-r3-r4,
            it*(p["CCin"]-C_C)+r1+r3,
            it*(p["CDin"]-C_D)+r3+r4,
            it*(p["CEin"]-C_E)+2*r1+r2]

def m_dropfactor(t, y, p):   # R1 consumes only 1 B / produces only 1 E (dropped the 2s)
    C_A, C_B, C_C, C_D, C_E = y
    it = p["F"]/p["V"]; r1=p["k1"]*C_B*C_B; r2=p["k2"]*C_A; r3=p["k3"]*C_B; r4=p["k4"]*C_B
    return [it*(p["CAin"]-C_A)-r2+r4,
            it*(p["CBin"]-C_B)-r1-r3-r4,       # should be -2 r1
            it*(p["CCin"]-C_C)+r1+r3,
            it*(p["CDin"]-C_D)+r3+r4,
            it*(p["CEin"]-C_E)+r1+r2]          # should be +2 r1

def m_wrongorder(t, y, p):   # R1 first order in B instead of second
    C_A, C_B, C_C, C_D, C_E = y
    it = p["F"]/p["V"]; r1=p["k1"]*C_B; r2=p["k2"]*C_A; r3=p["k3"]*C_B; r4=p["k4"]*C_B
    return [it*(p["CAin"]-C_A)-r2+r4,
            it*(p["CBin"]-C_B)-2*r1-r3-r4,
            it*(p["CCin"]-C_C)+r1+r3,
            it*(p["CDin"]-C_D)+r3+r4,
            it*(p["CEin"]-C_E)+2*r1+r2]

def m_nodilution(t, y, p):   # forgot the outflow term on every species
    C_A, C_B, C_C, C_D, C_E = y
    it = p["F"]/p["V"]; r1=p["k1"]*C_B*C_B; r2=p["k2"]*C_A; r3=p["k3"]*C_B; r4=p["k4"]*C_B
    return [it*p["CAin"]-r2+r4,
            it*p["CBin"]-2*r1-r3-r4,
            it*p["CCin"]+r1+r3,
            it*p["CDin"]+r3+r4,
            it*p["CEin"]+2*r1+r2]

def m_missproduct(t, y, p):  # R4 forgets to produce A (net stoichiometry wrong)
    C_A, C_B, C_C, C_D, C_E = y
    it = p["F"]/p["V"]; r1=p["k1"]*C_B*C_B; r2=p["k2"]*C_A; r3=p["k3"]*C_B; r4=p["k4"]*C_B
    return [it*(p["CAin"]-C_A)-r2,
            it*(p["CBin"]-C_B)-2*r1-r3-r4,
            it*(p["CCin"]-C_C)+r1+r3,
            it*(p["CDin"]-C_D)+r3+r4,
            it*(p["CEin"]-C_E)+2*r1+r2]

check("E1 clone (should pass)", base, 5)
check("E1 mutant: dropped 2s in R1", m_dropfactor, 2)
check("E1 mutant: R1 first-order", m_wrongorder, 2)
check("E1 mutant: no dilution term", m_nodilution, 2)
check("E1 mutant: R4 missing A product", m_missproduct, 2)

print(f"\n{sum(rows)}/{len(rows)} as expected")
sys.exit(0 if all(rows) else 1)

# Problem A1 — Isothermer CSTR, Reaktion 1. Ordnung

- **Stufe:** A (isotherm, linear)
- **id:** `a1_cstr_isothermal`
- **Autoritative Quelle (maschinenlesbar):** [`../reference/a1_cstr_isothermal.py`](../reference/a1_cstr_isothermal.py)
  — diese Karte dokumentiert nur; bei Abweichung gilt das Modul.

## Prompt (genau dieser Text geht an das LLM)

> A continuous stirred-tank reactor (CSTR) operates at constant liquid volume V and is
> perfectly mixed. A feed stream enters with constant volumetric flow rate F, inlet
> concentration CAin of species A and inlet concentration CBin of species B. Inside the
> reactor, A undergoes an irreversible first-order reaction A → B with rate constant k.
> The reactor is isothermal and the liquid density is constant.
>
> Provide a Python function `rhs(t, y, params)` for scipy.integrate.solve_ivp that returns
> the time derivatives of the reactor concentrations. Use the state vector y = [C_A, C_B]
> in mol/m³ in this exact order, and read parameters from the dict `params` with keys
> F, V, k, CAin, CBin (SI units). State any assumptions you make.

**I/O-Vertrag im Prompt (Designentscheidung):** Zustandsreihenfolge und Parameternamen sind
vorgegeben, damit LLM-Ausgaben *automatisch* vergleichbar sind. Das verrät die *Ontologie*
(welche Größen existieren), aber **nicht die Physik** (Terme, Vorzeichen, Reaktions-/Abflussterme,
Erhaltung) — die bleibt voll getestet. Wird in den Limitations als bewusste Vereinfachung genannt.

## Referenzmodell

Zustand `y = [C_A, C_B]` in mol/m³. Da ρ und V konstant sind, **erzwingt** die Gesamt-Massenbilanz
F_ein = F_aus = F (Konsequenz, keine freie Annahme). Alle Terme in mol/(m³·s):

$$\frac{dC_A}{dt} = \frac{F}{V}(C_{A,in} - C_A) - k\,C_A \qquad
  \frac{dC_B}{dt} = \frac{F}{V}(C_{B,in} - C_B) + k\,C_A$$

Für S = C_A + C_B gilt dS/dt = (F/V)(C_{A,in}+C_{B,in} − S): die Molbilanz A+B = C_{A,in}+C_{B,in}
gilt **im Stationärzustand**, nicht momentan (τ = V/F Relaxation). Deshalb integriert der
L4-Check bis zum eingeschwungenen Zustand.

### Testszenarien

| Szenario | F | V | k | C_A,in | Da=kτ |
|----------|---|---|---|--------|-------|
| base | 1/3600 m³/s | 1 m³ | 1/600 1/s | 1000 mol/m³ | 6 |
| low conversion | 1/3600 m³/s | 1 m³ | 0,5/3600 1/s | 800 mol/m³ | 0,5 |

## Validierung (umgesetzt in [`../validate.py`](../validate.py))

- **L2 Einheiten:** jeder Term mol/(m³·s), via `pint` durch die Kandidaten-`rhs` propagiert.
- **L3 Struktur:** Ableitungsfeld == Referenz an 400 Zufallspunkten (rel. Tol 1e-3).
- **L4 Physik:** (a) Erhaltung A+B = C_A,in im Stationärzustand; (b) Nicht-Negativität;
  (c) Grenzfall k→0 ⇒ C_A,ss → C_A,in.
- **L5 Numerik:** nRMSE der Trajektorien < 2 % je Szenario.

## Erwartete Fehlerklassen (Hypothesen für RQ2)

`missing-term` (B-Bilanz oder B-Abfluss weggelassen) · `sign` · `conservation-violation`
(B-Abfluss fehlt → B akkumuliert) · `units` (k-Term bei Ordnung ≠ 1 falsch generalisiert) ·
`wrong-parameter` (Konzentration vs. Stoffmenge, k·C_A vs. k·C_A·V).

*Alle diese Fälle sind in [`../test_validate_a1.py`](../test_validate_a1.py) als Mutanten
implementiert und werden von der Pipeline korrekt gefangen.*

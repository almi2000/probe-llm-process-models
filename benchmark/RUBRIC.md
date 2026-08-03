# Scoring-Rubrik

Jedes Benchmark-Problem wird in fünf Ebenen geprüft. Alle Prüfungen laufen **automatisch
und ausführbar** — keine LLM-Judges (das ist genau unsere Abgrenzung zu PSE-Bench).

## Prüf-Ebenen

| # | Ebene | Frage | Werkzeug | Ergebnis |
|---|-------|-------|----------|----------|
| L1 | Syntax | Läuft der erzeugte Code ohne Fehler? | Sandbox-`exec` | pass/fail |
| L2 | Dimensionen | Ist jeder Term einheitenkonsistent? | `pint` | pass/fail (+ Liste inkonsistenter Terme) |
| L3 | Struktur | Ist das ODE-System symbolisch äquivalent zur Referenz? | `sympy` (Normalisierung) | pass/partial/fail |
| L4 | Physik | Erhaltung, Vorzeichen, stationärer Zustand, Grenzfälle? | eigene Checks | Teil-Checks je Problem |
| L5 | Numerik | Trajektorie im Toleranzband der Referenz? | `solve_ivp` + nRMSE | pass/fail (+ Fehlerwert) |

## Composite-Score (0–5) pro Problem

Dimensionale Konsistenz ist Grundvoraussetzung — deshalb ist ein Einheitenfehler der
*gröbste* Fehler (Score 1), nicht ein Vorzeichenfehler bei ansonsten stimmigen Einheiten.

| Score | Bedeutung | Auslöser |
|-------|-----------|----------|
| **0** | Läuft nicht / unbrauchbar | L1 fail |
| **1** | Läuft, aber dimensional inkonsistent | L2 fail |
| **2** | Einheiten ok, aber Dynamik falsch (Vorzeichen/Term fehlt/falscher Koeffizient) | L3 fail |
| **3** | Feld stimmt an Stichproben, aber Trajektorie außerhalb Toleranz | L5 fail |
| **4** | Alles ok bis auf einen Physik-Teilcheck (z. B. leichte Negativität) | L4 fail |
| **5** | Vollständig korrekt: dimensionskonsistent, erhaltungstreu, Trajektorie im Band | alles pass |

**Hinweis zur Auflösung:** Bei exaktem L3-Feldvergleich landen Kandidaten meist bei 0–2
oder 5. Die mittleren Scores (3–4) füllen sich mit *echten* LLM-Ausgaben, die strukturell
nah, aber quantitativ/physikalisch unvollkommen sind. L4 dient primär der **Fehler­klassifikation**
(RQ2): es benennt, *warum* L3 gescheitert ist (Erhaltung vs. Grenzfall vs. Vorzeichen).

## Fehlerklassen (für die Fehleranalyse → RQ2)

Bei jedem Lauf werden auftretende Fehler kategorisiert. Diese Statistik ist eines der
wichtigsten Ergebnisse des Papers:

`syntax` · `units` · `sign` · `missing-term` · `wrong-parameter` ·
`conservation-violation` · `boundary/limit` · `hidden-assumption` · `over-specification`

## Toleranzen

- Numerik (L5): normalisierte RMSE der Zustandstrajektorien < **2 %** über das Testszenario.
- Stationärzustand: relative Abweichung < **1 %** vom analytischen Referenzwert.
- Mehrere Läufe pro Modell/Bedingung (Varianz berichten, min. 3).

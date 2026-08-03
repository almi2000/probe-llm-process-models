# Extended Abstract / Problem Statement (v1 — 2026-07-30)

> **Editor-Notiz (DE):** Das ist die geschärfte 1-Seiten-Fassung nach den ersten 6 Problemen.
> Paper-Text (Titel, Abstract, RQs, Contributions) ist **englisch** (Publikationssprache); meine
> Erläuterungen/Begründungen sind auf Deutsch eingerückt. Arbeitsname des Benchmarks:
> **PROBE** (*PROcess-model Benchmark, Executable*) — vorläufig, gern ändern.

---

## Working title

**How Well Do LLMs Build Physically Valid Process Models?
An Executable Physics-Validation Benchmark, and Where the Gap Actually Is**

## Abstract (draft, ~210 words)

Large language models (LLMs) are increasingly proposed as assistants for chemical process
modeling, yet existing benchmarks grade them with LLM judges, which are lenient and not
reproducible. We introduce **PROBE**, a benchmark and validation harness that scores
LLM-generated *first-principles* process models **objectively and executably**. Each generated
model is checked on five levels — runnability, dimensional consistency (units), structural
correctness against a reference derivative field, physical invariants (mass/energy conservation,
boundary and limit behavior), and numerical agreement with a reference simulation — with **no
LLM judges**. The benchmark spans ordinary-differential problems (reactors with mass and energy
balances), differential-algebraic problems (vapor–liquid flash / MESH equations), and coupled
multi-unit flowsheets (recycle), each with a hand-verified reference and a mutation-tested
scoring pipeline. In a first study, frontier models (Claude Sonnet 5, Claude Opus 4.8) produce
valid models across **all** problem types essentially without error — correctly handling energy
balances, variable-volume dilution, reaction stoichiometry, phase equilibrium, and recycle
bookkeeping — contradicting the prevailing narrative, and judge-based benchmarks, that process
modeling is where LLMs most often fail. This indicates the correctness gap, and hence the value
of retrieval and validation feedback, concentrates in **smaller and locally deployable models** —
the regime most relevant to cost-sensitive, on-premise industrial use — which we study next.

## Motivation / gap

> **DE:** Der Kern-Widerspruch, den wir ausnutzen.

Judge-based evaluation of process-modeling ability is the current default (e.g. PSE-Bench), but
those judges show a documented leniency bias (+0.85 on a 5-point scale vs. human experts). A
process model, unlike an essay, is *executable*: units either balance or they do not; a
conservation law either holds or it does not; a simulated trajectory either matches a reference
or it does not. This makes an **objective, reproducible, judge-free** benchmark both possible
and, we argue, necessary.

## Contributions

1. **PROBE** — a benchmark of first-principles process-modeling problems spanning ODE, DAE
   (algebraic MESH), and coupled-flowsheet types, each with a hand-verified reference model and
   a fixed I/O contract that makes LLM outputs automatically comparable.
2. **An executable physics-validation pipeline** (L1–L5): runnability, units (`pint`), structural
   equivalence (random-point field fingerprint), physical invariants (conservation, limits,
   non-negativity), and reference-trajectory agreement — validated on deliberately mutated models.
3. **A first empirical study** showing frontier LLMs are near-ceiling on process-model generation
   under objective checks, reframing the open question toward smaller/local models and toward the
   value of retrieval/validation feedback where a gap actually exists.
4. **A methodological by-product:** the signature *conservation-passes-but-field-differs* auto-detects
   a *valid alternative formulation* (e.g. a rate-constant convention) versus a genuine error.

## Preliminary results (condition C0, no auxiliary knowledge)

> **DE:** Prototyp-Läufe über den Claude-Code-Agenten (siehe Limitations). Ein Lauf je Zelle.

| Problem | Type | Sonnet 5 | Opus 4.8 |
|---|---|---|---|
| A1 isothermal CSTR | ODE | 5/5 | 5/5 |
| B1 non-isothermal CSTR (energy balance) | ODE | 5/5 | 5/5 |
| B2 semi-batch, variable volume | ODE | 5/5 | 5/5 |
| B3 second-order 2A→B | ODE | (convention*) | 5/5 |
| C1 binary flash (VLE/MESH) | DAE | 5/5 | 5/5 |
| C2 two CSTRs + recycle | flowsheet | 5/5 | 5/5 |

<sub>*A rate-constant convention divergence, not a physics error; disappears once the convention
is specified.</sub>

## Positioning vs. related work

- **PSE-Bench** (multi-judge, 2026): rates process modeling as the hardest PSE domain — but via
  lenient LLM judges. We use objective executable checks and find the opposite for frontier models.
- **LLM-SR / LLM-SRBench**: equation discovery *from data*; we synthesize models *from natural-language
  descriptions* (knowledge-driven, not data-driven).
- **Agentic flowsheet design** ("Context is all you need"): drives an external simulator; we test the
  correctness of the *governing equations* at the unit and small-flowsheet level.

## Limitations (be upfront)

> **DE:** Ehrlich benennen — schützt vor Reviewer-Kritik und definiert die nächsten Schritte.

- Generation currently via the Claude Code agent harness (system-prompt confound; temperature and
  exact minor version not pinned) → **prototype numbers**; final runs via controlled API, pinned
  model IDs, multiple seeds/runs with variance.
- Small problem set (6) and two frontier models so far; broaden to ~15–25 problems and add
  smaller/local (RTX-4070-class) and other-vendor models.
- A fixed I/O contract (state order, parameter names) isolates physics from variable-naming
  plumbing but is a simplification to document.
- Units check unreliable for transcendental terms (Arrhenius) → mitigated by suppressing
  L2 when the field matches the reference exactly.

## Next steps

Local/smaller models (Ollama, RTX 4070) to locate the actual gap; then conditions C1 (RAG) and
C2 (validation feedback) to measure how much each closes it; broaden the benchmark (incl. PFR
method-of-lines); controlled API runs for the final numbers.

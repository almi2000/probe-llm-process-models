# PROBE — Process-model Benchmark, Executable

[![DOI](https://zenodo.org/badge/1333486416.svg)](https://doi.org/10.5281/zenodo.21925826)

An **objective, judge-free** benchmark for LLM-generated **first-principles** chemical process models.
Instead of grading free text with an LLM judge, PROBE *executes* each generated model and checks it on
five levels:

1. **L1 — runnability**: the code imports and runs.
2. **L2 — units**: dimensional consistency (via `pint`).
3. **L3 — structure**: the derivative field matches a hand-verified reference at many random points
   (a numerical fingerprint — no fragile symbolic parsing).
4. **L4 — physics**: invariants hold (mass/energy conservation, boundary and limit behavior).
5. **L5 — numerics**: the simulated trajectory matches a reference simulation (nRMSE).

The composite score is `0–5`, set by the crudest failing level (units→1, structure→2, numerics→3,
physics→4, all pass→5). Algebraic (DAE) problems follow a parallel root-finding path.

## Problems (ten)

| Tier | ID | Unit operation |
|------|----|----------------|
| Textbook | A1, B1, B2, B3, C1, C2 | isothermal & non-isothermal CSTR, semi-batch, 2nd-order CSTR, binary flash, two-CSTR flowsheet with recycle |
| Harder | D1 | dynamic PFR via method of lines (convection–reaction PDE) |
| Harder | D2 | Van de Vusse multiple-reaction CSTR |
| Harder | D3 | non-ideal binary flash with NRTL activity coefficients (DAE) |
| Anti-leakage | E1 | **procedurally generated** reaction network (appears in no textbook) |

## Repository layout

```
benchmark/
  reference/      hand-verified reference models (the ground truth per problem)
  problems/       human-readable problem cards
  validate.py     the five-level executable pipeline
  run_llm.py      generate + score via an OpenAI-compatible API (LM Studio / Gemini)
  score_n5.py     score agent-generated frontier candidates in results/candidates_n5/
  results/        all generation + scoring records (JSON), per model and run
  test_validate_*.py   mutant tests: deliberately broken models must be caught
paper/            manuscript (LaTeX) + figures
```

## Reproduce

Requires Python 3.11+.

```bash
python -m venv .venv
.venv/Scripts/pip install -r requirements.txt   # Linux/macOS: .venv/bin/pip
```

**Validate the pipeline itself** (the reference models score 5/5; deliberately mutated models are
caught with the correct error class):

```bash
.venv/Scripts/python benchmark/test_validate_a1.py
.venv/Scripts/python benchmark/test_validate_bcd.py
.venv/Scripts/python benchmark/test_validate_d.py
.venv/Scripts/python benchmark/test_validate_e.py
```

**Local models (LM Studio)** — start the server, load a model, then:

```bash
.venv/Scripts/python benchmark/run_llm.py --provider lmstudio --model auto \
    --base-url http://localhost:1234/v1 --problem all --runs 5 --temperature 0.4
```

**Cloud models (Gemini)** — put your key in a local `.env` file (never committed; see `.gitignore`):

```bash
.venv/Scripts/python benchmark/run_llm.py --provider gemini --model gemini-2.5-flash \
    --problem all --runs 5 --temperature 0.4 --label "Gemini 2.5 Flash" --max-tokens 16000
```

**Frontier Claude models** were generated under the same single-turn, no-tools protocol and their
candidate code saved to `benchmark/results/candidates_n5/{PID}_{modeltag}_r{run}.py`; score them with:

```bash
.venv/Scripts/python benchmark/score_n5.py
```

**Aggregate** into the per-(model, problem) tables:

```bash
.venv/Scripts/python benchmark/aggregate.py
.venv/Scripts/python benchmark/make_table2.py
```

All raw records are already included under `benchmark/results/`, so the tables in the paper can be
regenerated without re-querying any model.

## Notes on evaluation

- Every model is evaluated identically: a single prompt, no tools, no iterative revision, `n=5`
  samples. Scores are reported as mean ± population standard deviation.
- The `E1` reaction network is drawn by a random generator (atom-balanced, first/second order), so it
  appears in no textbook and can be regenerated blind — an explicit control against memorization.

## License

MIT — see [LICENSE](LICENSE).

## Citation

See [CITATION.cff](CITATION.cff). If you use PROBE, please cite the repository (and the accompanying
preprint once available).

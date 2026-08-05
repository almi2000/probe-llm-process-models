import sys, pathlib, json
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from run_candidate import PROBLEMS, load_module
from run_llm import build_prompt
out = {pid: build_prompt(load_module(p)) for pid, p in PROBLEMS.items()}
(HERE / "_prompts.json").write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
print("prompts:", list(out))
print("D-prompt lengths:", {k: len(out[k]) for k in ("D1", "D2", "D3")})

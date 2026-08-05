import sys, pathlib, time
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import llm
t = time.time()
try:
    r = llm.generate("lmstudio", "llama-3.2-3b-instruct", "Reply with only: OK",
                     temperature=0.0, max_tokens=20, base_url="http://192.168.1.124:1234/v1")
    print(f"GEN OK in {time.time()-t:.1f}s -> {r[:40]!r}")
except Exception as e:
    print(f"GEN FAIL in {time.time()-t:.1f}s -> {str(e)[:140]!r}")

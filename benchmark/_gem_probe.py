import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import llm
try:
    r = llm.generate("gemini", "gemini-2.5-flash", "Return only the number 7.",
                     temperature=0.0, max_tokens=50)
    print("gemini OK ->", repr(r[:60]))
except Exception as e:
    print("gemini ERR ->", repr(str(e)[:200]))

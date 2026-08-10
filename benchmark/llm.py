"""OpenAI-compatible LLM client for local (LM Studio) and cloud (Gemini/OpenRouter) models.

LM Studio exposes an OpenAI-compatible server on http://localhost:1234/v1, so the same code
path covers local and cloud models - only base_url/key/model differ. Cloud keys come from the
environment / .env (never hard-coded, never passed through chat).
"""
from __future__ import annotations

import os
import re

try:
    from dotenv import load_dotenv
    import pathlib
    _root = pathlib.Path(__file__).resolve().parent.parent
    for _fn in (".env", ".env.txt"):
        _p = _root / _fn
        if _p.exists():
            load_dotenv(_p, encoding="utf-8-sig")  # utf-8-sig strips a Notepad BOM
except Exception:
    pass

from openai import OpenAI

PROVIDERS = {
    "lmstudio":  {"base_url": "http://localhost:1234/v1",
                  "key_env": None, "dummy_key": "lm-studio"},
    "gemini":    {"base_url": "https://generativelanguage.googleapis.com/v1beta/openai/",
                  "key_env": ["GEMINI_API_KEY", "GOOGLE_API_KEY"], "dummy_key": None},
    "openrouter": {"base_url": "https://openrouter.ai/api/v1",
                   "key_env": ["OPENROUTER_API_KEY"], "dummy_key": None},
}

SYSTEM_PROMPT = (
    "You are an expert in chemical process engineering, thermodynamics and dynamic process "
    "modeling. This is a single-shot code-generation task: reason internally and answer with "
    "exactly one Python code block, and no text before or after it."
)


def _client(provider, base_url=None):
    cfg = PROVIDERS[provider]
    names = cfg["key_env"]
    if names:
        key = next((os.environ[n] for n in names if os.environ.get(n)), None)
        if not key:
            raise RuntimeError(f"missing API key ({' or '.join(names)}) - put it in the .env file")
    else:
        key = cfg["dummy_key"]
    # generous timeout: reasoning models can spend many minutes on the thinking trace
    return OpenAI(base_url=base_url or cfg["base_url"], api_key=key, timeout=1800.0)


def list_models(provider, base_url=None):
    return [m.id for m in _client(provider, base_url).models.list().data]


def chat(provider, model, messages, temperature=0.0, max_tokens=8000, base_url=None):
    resp = _client(provider, base_url).chat.completions.create(
        model=model, messages=messages, temperature=temperature, max_tokens=max_tokens)
    return resp.choices[0].message.content or ""


def generate(provider, model, user_prompt, system=SYSTEM_PROMPT, temperature=0.0,
             max_tokens=8000, base_url=None, thinking=None):
    """thinking: None = model default; True = force reasoning; False = suppress it.

    Qwen3/Qwen3.5 honour the soft-switch tokens ``/think`` and ``/no_think`` anywhere in the prompt,
    which is the most runtime-portable way to toggle the reasoning trace over an OpenAI-compatible
    endpoint (works through LM Studio / llama.cpp without server-specific extra_body).
    """
    if thinking is True:
        user_prompt = user_prompt + "\n\n/think"
    elif thinking is False:
        user_prompt = user_prompt + "\n\n/no_think"
    return chat(provider, model,
                [{"role": "system", "content": system},
                 {"role": "user", "content": user_prompt}],
                temperature=temperature, max_tokens=max_tokens, base_url=base_url)


def extract_code(text):
    """Pull the Python function out of a model reply: drop <think> traces, take code fences."""
    text = re.sub(r"<think>.*?</think>", "", text, flags=re.DOTALL | re.IGNORECASE)
    blocks = re.findall(r"```(?:python)?\s*(.*?)```", text, flags=re.DOTALL)
    if blocks:
        return "\n\n".join(b.strip() for b in blocks)
    # Unclosed fence (e.g. output truncated mid-block): take everything after the opening fence.
    m = re.search(r"```(?:python)?\s*(.*)$", text, flags=re.DOTALL)
    if m:
        return m.group(1).strip()
    return text.strip()

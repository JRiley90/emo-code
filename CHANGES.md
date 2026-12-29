# CHANGES — emo-code

29 Dec 2026. Path edits only; no logic changed.

| File | Line | Before | After |
|---|---|---|---|
| `verification_package/scripts/emo_exact.py` | 2 (before edit) | `src = open("/tmp/claude-0/-home-claude/e5d3275e-ff02-5318-a5ee-ad0fd787576c/scratchpad/emo_resource.py").read()` | `src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "emo_resource.py")).read()` |
| `verification_package/scripts/emo_exact.py` | 1 (inserted) | (no line) | `import os` |
| `emo_exact.py` | 2 (before edit) | `src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "emo_resource.py")).read()` | `src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "verification_package", "scripts", "emo_resource.py")).read()` |

- `verification_package/scripts/emo_exact.py` needed `os`, so `import os` was added at line 1. `emo_resource.py` is in the same folder.
- Top-level `emo_exact.py`: chose a relative path to `verification_package/scripts/emo_resource.py` rather than copying `emo_resource.py` beside it, so there is only one copy of `emo_resource.py` and the package folder stays as it was. `os` was already imported.

- Added `LICENSE` (MIT).

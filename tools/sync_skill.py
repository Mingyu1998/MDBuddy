#!/usr/bin/env python3
"""Mirror skills/mdbuddy (canonical; Claude Code plugin layout) to its two copies:

* .agents/skills/mdbuddy  the cross-agent location read by Codex, Gemini CLI and other Agent Skills
                          clients when they work inside this repository
* src/mdbuddy/skill       shipped with the Python package, for `mdbuddy skill install`

A test fails if a copy differs.
"""
import shutil
from pathlib import Path

root = Path(__file__).resolve().parents[1]
src = root / "skills" / "mdbuddy"
for dst in (root / ".agents" / "skills" / "mdbuddy", root / "src" / "mdbuddy" / "skill"):
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(src, dst)
    print(f"synced {src} -> {dst}")

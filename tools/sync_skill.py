#!/usr/bin/env python3
"""Mirror the skills in skills/ (canonical; Claude Code plugin layout) to their two copies:

* .agents/skills/<name>   the cross-agent location read by Codex, Gemini CLI and other Agent Skills
                          clients when they work inside this repository
* src/mdbuddy/skill/<name> shipped with the Python package, for `mdbuddy skill install`

A test fails if a copy differs.
"""
import shutil
from pathlib import Path

root = Path(__file__).resolve().parents[1]
for folder in (root / ".agents" / "skills", root / "src" / "mdbuddy" / "skill"):
    if folder.exists():
        shutil.rmtree(folder)
    shutil.copytree(root / "skills", folder)
    print(f"synced {root / 'skills'} -> {folder}")

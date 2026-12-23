"""Isolated subprocess launcher for the unmodified V50 scripts."""
import subprocess
import sys
from pathlib import Path

from heptapod.paths import baseline_path, baseline_file

STAGES = {
    "atlas": ["organs47.py"],
    "audit": ["pack47.py", "whole47.py", "verify47.py", "backlog47.py"],
    "organs": ["physiology47.py", "voice47.py"],
    "physiology": ["physiology48.py", "physiology49.py"],
    "view": ["viewer47.py", "export47.py", "viewer50.py"],
    "prior": ["verify46.py", "verify45.py"],
}


def plan(stage: str, node: bool = False):
    """Return ordered (executable, script) pairs; perform no I/O."""
    stages = list(STAGES) if stage == "all" else ["physiology", "view"] if stage == "refresh" else [stage]
    for name in stages:
        if name not in STAGES:
            raise ValueError(f"Unknown V50 stage: {name}")
        for script in STAGES[name]:
            yield sys.executable, script
        if name == "view" and node:
            for script in ("test_viewer47.mjs", "test_viewer50.mjs"):
                yield "node", script


def run(stage: str = "all", *, node: bool = False, baseline_dir: str | Path | None = None):
    root = baseline_path(baseline_dir)
    for exe, script in plan(stage, node):
        baseline_file(script, root)
        print("==>", script, flush=True)
        subprocess.run([exe, script], cwd=root, check=True)

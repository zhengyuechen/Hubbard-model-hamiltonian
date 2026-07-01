"""Pytest configuration: make the src/ package importable without installation.

Also exclude `results/` from collection: those folders hold immutable run artifacts,
including standalone scripts (e.g. a `test_phase1.py`) that call ``sys.exit`` and would
abort a top-level ``pytest`` run. The real test suite lives in ``tests/``.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent / "src"))

collect_ignore_glob = ["results/*", "pre-code/*"]

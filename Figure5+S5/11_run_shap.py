#!/usr/bin/env python3
"""V4 SHAP — delegates to gen_shap.py (same V4 pipeline code)."""
import subprocess, sys
from pathlib import Path
script = Path(__file__).resolve().parent / "gen_shap.py"
subprocess.run([sys.executable, str(script)], check=False)

#!/usr/bin/env python3
"""Same as router/scripts/baseline.py (reference figures into boards/NAME/baseline.json)."""
import os, runpy, sys
runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "router", "scripts", "baseline.py"), run_name="__main__")

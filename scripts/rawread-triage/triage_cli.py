#!/usr/bin/env python3
"""Standalone CLI launcher for GRM v17 raw-read triage and hygiene guards."""

from __future__ import annotations

import pathlib
import sys

_HERE = pathlib.Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from rawread_triage.cli import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())

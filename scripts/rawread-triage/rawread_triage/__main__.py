"""Module entrypoint for ``python3 -m rawread_triage``."""

from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())

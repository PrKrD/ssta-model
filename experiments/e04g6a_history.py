"""Repeat the isolated historical service in a new evidence directory."""

import sys
from pathlib import Path

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import e04g4d_history as historical

    historical.D = historical.D.with_name("e04g6a")
    historical.main(sys.argv[1])

"""Build the V55 whole-body anatomy from a checkout."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

if __name__ == "__main__":
    from heptapod.cli import main
    main(["v55", *sys.argv[1:]])

"""V54 compatibility entry point and public API facade; implementation is packaged."""
from heptapod.cli import run54_main as main

if __name__ == "__main__":
    main()
else:
    from heptapod.reintegration import ANGLES, rotate, section, sweep, simulate, run

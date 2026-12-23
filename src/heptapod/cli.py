"""Command line entry points for editable checkouts and installed wheels."""
import argparse
import os

from heptapod import __version__
from heptapod.legacy import STAGES


def v54_arguments(parser):
    parser.add_argument("--output-dir", help="Report and NPZ directory (default: outputs/v54)")


def legacy_arguments(parser):
    parser.add_argument("stage", nargs="?", default="all", choices=[*STAGES,"all","refresh"])
    parser.add_argument("--node", action="store_true", help="Also run the Node viewer tests")
    parser.add_argument("--baseline-dir", help="V50 script and resource directory")


def _run54(args):
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    from heptapod.reintegration import run
    from heptapod.paths import output_path
    print(run(args.output_dir))
    print("Output:", output_path("v54", args.output_dir))


def _legacy(args):
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    from heptapod.legacy import run
    run(args.stage, node=args.node, baseline_dir=args.baseline_dir)


def run54_main(argv=None):
    parser = argparse.ArgumentParser(description="Run V54 from the installed package")
    v54_arguments(parser)
    _run54(parser.parse_args(argv))


def legacy_main(argv=None):
    parser = argparse.ArgumentParser(description="Run the historical V50 stages")
    legacy_arguments(parser)
    _legacy(parser.parse_args(argv))


def main(argv=None):
    parser = argparse.ArgumentParser(prog="heptapod")
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="command", required=True)
    v54 = commands.add_parser("v54", help="Run V54 limb integration")
    v54_arguments(v54)
    v54.set_defaults(action=_run54)
    legacy = commands.add_parser("legacy", help="Run the historical V50 pipeline")
    legacy_arguments(legacy)
    legacy.set_defaults(action=_legacy)
    args = parser.parse_args(argv)
    args.action(args)

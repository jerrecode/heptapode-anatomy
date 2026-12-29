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


def _run55(args):
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    from heptapod.genesis55.export import run
    from heptapod.paths import output_path
    report = run(output_path("v55", args.output_dir))
    for name, passed in report["checks"].items():
        print("ok  " if passed else "FAIL", name)
    if not report["all_passed"]:
        raise SystemExit(1)


def _run56(args):
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    from heptapod.genesis56.export import run
    from heptapod.paths import output_path
    report = run(output_path("v56", args.output_dir))
    for name, passed in report["checks"].items():
        print("ok  " if passed else "FAIL", name)
    if not report["all_passed"]:
        raise SystemExit(1)


def _run59(args):
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    from heptapod.genesis59.export import run
    from heptapod.paths import output_path
    report = run(output_path("v59", args.output_dir))
    for name, passed in report["checks"].items():
        print("ok  " if passed else "FAIL", name)
    if not report["all_passed"]:
        raise SystemExit(1)


def _run57(args):
    from heptapod.voice57.export import run
    from heptapod.paths import output_path
    report = run(output_path("v57", args.output_dir))
    for name, passed in report["checks"].items():
        print("ok  " if passed else "FAIL", name)
    if not report["all_passed"]:
        raise SystemExit(1)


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
    v55 = commands.add_parser("v55", help="Build the V55 whole-body anatomy, viewer and report")
    v55.add_argument("--output-dir", help="Output directory (default: outputs/v55)")
    v55.set_defaults(action=_run55)
    v56 = commands.add_parser("v56", help="Build the V56 fine anatomy: branches, valves, bones, viewer and report")
    v56.add_argument("--output-dir", help="Output directory (default: outputs/v56)")
    v56.set_defaults(action=_run56)
    v57 = commands.add_parser("voice", help="Simulate the voice organ (V57), render its sounds and check the physics")
    v57.add_argument("--output-dir", help="Output directory (default: outputs/v57)")
    v57.set_defaults(action=_run57)
    v59 = commands.add_parser("v59", help="Build V59: the fine anatomy with the voice organ and its hammers inside")
    v59.add_argument("--output-dir", help="Output directory (default: outputs/v59)")
    v59.set_defaults(action=_run59)
    legacy = commands.add_parser("legacy", help="Run the historical V50 pipeline")
    legacy_arguments(legacy)
    legacy.set_defaults(action=_legacy)
    from heptapod.genesis60 import register
    register(commands)
    args = parser.parse_args(argv)
    args.action(args)

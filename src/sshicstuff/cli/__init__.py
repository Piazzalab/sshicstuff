"""The `sshicstuff` command line: one subcommand per class of COMMANDS.

The commands live by theme: prepare.py (design, subsample, graal2cool, merge, balance),
contacts.py (associate, filter, dsdnaonly, ssdnaonly, coverage), profiles.py (profile, rebin,
probe2probe, stats, compare, aggregate), pipeline.py (pipeline) and view.py (plot4c, view).
base.py holds what they share.
"""

from __future__ import annotations

import difflib
import inspect
import sys

from sshicstuff import __version__
from sshicstuff.cli.base import ArgumentParser, Command
from sshicstuff.cli.contacts import Associate, Coverage, DsdnaOnly, Filter, SsdnaOnly
from sshicstuff.cli.pipeline import Pipeline
from sshicstuff.cli.prepare import Balance, Design, Graal2Cool, Merge, Subsample
from sshicstuff.cli.profiles import Aggregate, Compare, Probe2Probe, Profile, Rebin, Stats
from sshicstuff.cli.view import Plot4C, View

DESCRIPTION = """
Single-stranded DNA Hi-C (ssHi-C) analysis toolkit.

Works on fragment-level .cool files; `pipeline` also accepts the legacy graal matrix.
"""

EPILOG = "`sshicstuff <command> -h` lists the options of one command."

# Subcommands in the order `sshicstuff -h` lists them: that of an analysis.
COMMANDS: dict[str, type[Command]] = {
    "design": Design,
    "subsample": Subsample,
    "graal2cool": Graal2Cool,
    "merge": Merge,
    "balance": Balance,
    "pipeline": Pipeline,
    "associate": Associate,
    "filter": Filter,
    "dsdnaonly": DsdnaOnly,
    "ssdnaonly": SsdnaOnly,
    "coverage": Coverage,
    "profile": Profile,
    "rebin": Rebin,
    "probe2probe": Probe2Probe,
    "stats": Stats,
    "compare": Compare,
    "aggregate": Aggregate,
    "plot4c": Plot4C,
    "view": View,
}


def build_parser() -> ArgumentParser:
    """The `sshicstuff` parser: one subparser per entry of COMMANDS."""
    parser = ArgumentParser(prog="sshicstuff", description=DESCRIPTION, epilog=EPILOG)
    parser.add_argument("-v", "--version", action="version", version=__version__,
                        help="show the version and exit")
    sub = parser.add_subparsers(title="commands", dest="command", metavar="<command>",
                                required=True)
    for name, command_class in COMMANDS.items():
        p = sub.add_parser(name, help=command_class.summary,
                           description=inspect.getdoc(command_class))
        command_class.add_arguments(p)
        p.set_defaults(command_class=command_class, parser=p)
    return parser


def parse_args(argv: list[str]):
    """Parse a full command line. The command name is case-insensitive."""
    parser = build_parser()
    if argv and not argv[0].startswith("-"):
        name = argv[0].lower()
        if name not in COMMANDS:
            close = difflib.get_close_matches(name, COMMANDS, n=1)
            hint = f", did you mean '{close[0]}'?" if close else ""
            parser.error(f"unknown command '{argv[0]}'{hint}")
        argv = [name, *argv[1:]]

    args, extra = parser.parse_known_args(argv)
    # argparse stops at the first group of positionals: `merge a.cool -o out.cool b.cool`
    if args.command == "merge" and not any(e.startswith("-") for e in extra):
        args.cools += extra
        extra = []
    if extra:
        args.parser.error(f"unrecognized arguments: {' '.join(extra)}")
    return args


def main(argv: list[str] | None = None) -> None:
    """Entry point of the `sshicstuff` command (argv: sys.argv[1:] when None)."""
    argv = sys.argv[1:] if argv is None else argv
    if not argv:
        build_parser().print_help()
        raise SystemExit(1)
    args = parse_args(argv)
    args.command_class(args).execute()

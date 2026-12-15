"""What every command shares: the parser, its colored help, and the command base class."""

from __future__ import annotations

import argparse
import re

from rich.console import Console
from rich.text import Text
from rich_argparse import RawDescriptionRichHelpFormatter


class HelpFormatter(RawDescriptionRichHelpFormatter):
    """Colored help that keeps the line breaks of the descriptions and appends the default of an
    option when it tells something (not None, False or empty)."""

    text_markup = False  # descriptions are plain text, brackets included
    group_name_formatter = str.capitalize

    def __init__(self, prog, **kwargs):
        kwargs.setdefault("max_help_position", 34)
        super().__init__(prog, **kwargs)

    def _get_help_string(self, action):
        text = action.help or ""
        if (action.option_strings and "(default:" not in text
                and action.default not in (None, False, [], argparse.SUPPRESS)):
            if isinstance(action.default, list):
                text += f" (default: {' '.join(map(str, action.default))})"
            else:
                text += " (default: %(default)s)"
        return text


class Store(argparse.Action):
    """The default action: an option given twice adds up if it takes a list (-b 1000 -b 5000) and
    is an error otherwise, where argparse silently keeps the last value."""

    def __call__(self, parser, namespace, values, option_string=None):
        seen = getattr(namespace, "given", set())
        if self.dest in seen:
            if not isinstance(values, list):
                parser.error(f"argument {'/'.join(self.option_strings)}: given more than once")
            values = getattr(namespace, self.dest) + values
        setattr(namespace, self.dest, values)
        namespace.given = seen | {self.dest}


class ArgumentParser(argparse.ArgumentParser):
    """argparse with the colored help above and short, colored errors."""

    def __init__(self, **kwargs):
        kwargs.setdefault("formatter_class", HelpFormatter)
        super().__init__(**kwargs)
        self.register("action", None, Store)
        # Python < 3.14 takes -1e-3 for an option instead of a number
        self._negative_number_matcher = re.compile(r"^-\.?\d")

    def error(self, message):
        console = Console(stderr=True, highlight=False, soft_wrap=True)
        console.print(Text.assemble(("error: ", "bold red"), message))
        console.print(Text.assemble("See ", (f"{self.prog} --help", "cyan")))
        raise SystemExit(2)


class Command:
    """One subcommand: `add_arguments` declares its command line, `execute` runs it on the parsed
    arguments. The class docstring is the description `sshicstuff <command> -h` prints.

    `execute` imports the modules it needs itself: pandas, cooler and dash are slow to load, and
    the help does not need them."""

    summary = ""  # one line in `sshicstuff -h`

    def __init__(self, args: argparse.Namespace):
        self.args = args

    @staticmethod
    def add_arguments(p: argparse.ArgumentParser) -> None:
        raise NotImplementedError

    def execute(self) -> None:
        raise NotImplementedError


def required_group(p: argparse.ArgumentParser):
    """The group of the help that lists the options a command cannot run without."""
    group = p.add_argument_group("required arguments")
    p._action_groups.insert(0, p._action_groups.pop())  # before the options
    return group


def add_force(p) -> None:
    p.add_argument("-F", "--force", action="store_true", help="overwrite existing outputs")

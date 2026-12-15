"""The command line, as the users' scripts call it.

These tests pin the options and what each command receives, so that scripts keep working."""

import subprocess
import sys

import pytest

from sshicstuff.cli import COMMANDS, main, parse_args


def parse(line: str) -> dict:
    return vars(parse_args(line.split()))


# The shortest valid command line of each command, and the options it accepts.
MINIMAL = {
    "design": "-f g.fa --outdir out",
    "subsample": "-i r.fq",
    "graal2cool": "-m s.txt -f f.txt -o o.cool",
    "merge": "-o o.cool a.cool b.cool",
    "balance": "-m a.cool",
    "pipeline": "-m a.cool -c o.csv -C c.tsv",
    "associate": "-m a.cool -c o.csv",
    "filter": "-m a.cool -c o.csv",
    "dsdnaonly": "-m a.cool -c o.csv -o out",
    "ssdnaonly": "-m a.cool -c o.csv -o out",
    "coverage": "-m a.cool",
    "profile": "-c o.csv -C c.tsv -f f.tsv",
    "rebin": "-b 1000 -C c.tsv -p p.tsv",
    "probe2probe": "-c o.csv -f f.tsv",
    "stats": "-c o.csv -C c.tsv -m a.cool -p p.tsv",
    "compare": "-s s.tsv -r r.tsv -n ref",
    "aggregate": "-c o.csv -C c.tsv -p p.tsv --cen",
    "plot4c": "-c o.csv -C c.tsv -p p.tsv",
    "view": "",
}


def test_every_command_has_a_minimal_line():
    assert set(MINIMAL) == set(COMMANDS)


@pytest.mark.parametrize("command, line", MINIMAL.items())
def test_minimal_line(command, line):
    assert parse(f"{command} {line}")["command_class"] is COMMANDS[command]


@pytest.mark.parametrize("command", COMMANDS)
def test_help(command, capsys):
    with pytest.raises(SystemExit) as stop:
        main([command, "--help"])
    assert stop.value.code == 0
    assert f"sshicstuff {command}" in capsys.readouterr().out


@pytest.mark.parametrize("line, option, value", [
    ("pipeline", "binning_sizes", [1000]),
    ("pipeline -b 1000 2000", "binning_sizes", [1000, 2000]),
    ("pipeline -b 1000 -b 2000", "binning_sizes", [1000, 2000]),
    ("pipeline -E mitochondrion 2_micron -F", "exclude", ["mitochondrion", "2_micron"]),
    ("pipeline", "window_telo", 15_000),
    ("aggregate", "exclude", []),
    ("aggregate -E a -E b", "exclude", ["a", "b"]),
    ("aggregate -E a b", "exclude", ["a", "b"]),
    ("aggregate", "window", 150_000),
    ("balance", "ignore_diags", 2),
    ("coverage --normalize ICE_balanced", "normalize", "ice_balanced"),
    ("plot4c -y -1e-3", "ymin", -0.001),
    ("plot4c -Y -0.5", "ymax", -0.5),
    ("subsample", "compress", False),
    ("merge -F c.cool", "cools", ["c.cool", "a.cool", "b.cool"]),
])
def test_values(line, option, value):
    command, _, options = line.partition(" ")
    assert parse(f"{command} {options} {MINIMAL[command]}")[option] == value


def test_merge_takes_files_on_both_sides_of_the_options():
    assert parse("merge a -o out b -F c")["cools"] == ["a", "b", "c"]


def test_command_name_is_case_insensitive():
    assert parse("Balance -m a.cool")["command"] == "balance"


@pytest.mark.parametrize("line", [
    "rebin -b 1000 -b 5000 -C c.tsv -p p.tsv",
    "aggregate -c o.csv -C c.tsv -p p.tsv",
    "aggregate -c o.csv -C c.tsv -p p.tsv --cen --tel",
    "pipeline -m a.cool -s s.txt -c o.csv -C c.tsv",
    "coverage -m a.cool --normalize wrong",
    "balance -m a.cool extra",
    "pipelin",
])
def test_refused(line):
    with pytest.raises(SystemExit) as stop:
        parse(line)
    assert stop.value.code == 2


def test_help_does_not_load_the_analysis_modules():
    code = ("import sys, sshicstuff.cli as c; c.build_parser(); "
            "sys.exit(any(m in sys.modules for m in ('pandas', 'cooler', 'dash')))")
    assert subprocess.run([sys.executable, "-c", code]).returncode == 0

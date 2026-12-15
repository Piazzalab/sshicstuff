"""sshicstuff: analysis toolkit for single-stranded DNA Hi-C (ssHi-C) data.

Layout:
    cli/    the `sshicstuff` command and its subcommands
    core/   design, contacts, profiles, statistics and the full pipeline
    plot/   static figures
    gui/    the interactive viewer (`sshicstuff view`)
    log.py  the logger every module shares
"""

import importlib.metadata

__version__ = importlib.metadata.version("sshicstuff")

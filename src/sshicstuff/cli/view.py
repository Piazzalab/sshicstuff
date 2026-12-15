"""Commands that show the profiles: plot4c (static figures) and view (interactive)."""

from __future__ import annotations

from sshicstuff.cli.base import Command, required_group
from sshicstuff.cli.profiles import add_chr_coord, add_oligos


class Plot4C(Command):
    """
    Plot the 4C-like profile of each probe, one figure per probe.
    """

    summary = "plot the 4C-like profile of each probe"

    @staticmethod
    def add_arguments(p):
        r = required_group(p)
        add_oligos(r)
        add_chr_coord(r)
        r.add_argument("-p", "--profile", required=True, metavar="TSV", help="profile to plot")
        p.add_argument("-o", "--output", metavar="DIR", help="output directory")
        p.add_argument("-e", "--file-extension", default="pdf", metavar="EXT",
                       help="pdf, png, svg...")
        p.add_argument("-R", "--region", help="chromosome or chr:start-end to plot (default: the whole genome)")
        p.add_argument("-r", "--rolling-window", type=int, default=1, metavar="N",
                       help="smooth over this many bins")
        p.add_argument("-L", "--log", action="store_true", help="log scale")
        p.add_argument("-y", "--ymin", type=float, metavar="Y", help="lowest value of the y axis")
        p.add_argument("-Y", "--ymax", type=float, metavar="Y", help="highest value of the y axis")
        p.add_argument("-W", "--width", type=int, default=1200, metavar="PX", help="figure width")
        p.add_argument("-H", "--height", type=int, default=600, metavar="PX", help="figure height")

    def execute(self):
        from sshicstuff import plot
        from sshicstuff.core.io import require_exists

        args = self.args
        for path in (args.profile, args.chr_coord, args.oligo_capture):
            require_exists(path)
        plot.plot_profiles(
            profile_path=args.profile,
            oligo_capture_path=args.oligo_capture,
            chr_coord_path=args.chr_coord,
            output_dir=args.output,
            extension=args.file_extension,
            region=args.region,
            rolling_window=args.rolling_window,
            log_scale=args.log,
            user_y_min=args.ymin,
            user_y_max=args.ymax,
            width=args.width,
            height=args.height,
        )


class View(Command):
    """
    Start the interactive viewer of the 4C-like profiles, on http://localhost:8050.
    """

    summary = "start the interactive viewer"

    @staticmethod
    def add_arguments(p):
        pass

    def execute(self):
        from sshicstuff.gui.app import app
        from sshicstuff.log import logger

        logger.info("[View] Launching interactive viewer…")
        app.run_server(host="0.0.0.0", port=8050, debug=True, use_reloader=False)

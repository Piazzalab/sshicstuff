"""Commands on the profiles of the probes: profile, rebin, probe2probe, stats, compare, aggregate."""

from __future__ import annotations

from pathlib import Path

from sshicstuff.cli.base import Command, add_force, required_group


def add_oligos(group) -> None:
    group.add_argument("-c", "--oligo-capture", required=True, metavar="TABLE",
                       help="oligo capture table with fragments (made by `associate`)")


def add_chr_coord(group) -> None:
    group.add_argument("-C", "--chr-coord", required=True, metavar="TABLE",
                       help="chromosome coordinates")


class Profile(Command):
    """
    Build the genome-wide 4C-like profile of each probe, at the fragment level.
    """

    summary = "build the 4C-like profile of each probe"

    @staticmethod
    def add_arguments(p):
        r = required_group(p)
        add_oligos(r)
        add_chr_coord(r)
        r.add_argument("-f", "--filtered-table", required=True, metavar="TSV",
                       help="contacts of the probes (made by `filter`)")
        p.add_argument("-o", "--output", metavar="TSV", help="output profile")
        p.add_argument("-a", "--additional", metavar="TABLE", help="groups of probes to add")
        p.add_argument("-N", "--normalize", action="store_true",
                       help="divide each profile by its total (fraction_viewpoint)")
        add_force(p)

    def execute(self):
        from sshicstuff.core import profiles, schemas
        from sshicstuff.core.io import require_exists

        args = self.args
        for path in (args.filtered_table, args.oligo_capture, args.chr_coord):
            require_exists(path)
        profiles.build_profile(
            filtered_table_path=args.filtered_table,
            oligo_capture_with_frag_path=args.oligo_capture,
            chromosomes_coord_path=args.chr_coord,
            output_path=args.output,
            additional_groups_path=args.additional,
            normalization=(schemas.Normalization.FRACTION_VIEWPOINT if args.normalize
                           else schemas.Normalization.NONE),
            force=args.force,
        )


class Rebin(Command):
    """
    Sum a fragment-level 4C-like profile into bins of a fixed size.
    """

    summary = "rebin a 4C-like profile"

    @staticmethod
    def add_arguments(p):
        r = required_group(p)
        r.add_argument("-b", "--binsize", type=int, required=True, metavar="BP", help="bin size")
        add_chr_coord(r)
        r.add_argument("-p", "--profile", required=True, metavar="TSV",
                       help="fragment-level profile (made by `profile`)")
        p.add_argument("-o", "--output", metavar="TSV", help="output profile")
        add_force(p)

    def execute(self):
        from sshicstuff.core import profiles
        from sshicstuff.core.io import require_exists

        require_exists(self.args.profile)
        require_exists(self.args.chr_coord)
        profiles.rebin_profile(
            contacts_unbinned_path=self.args.profile,
            chromosomes_coord_path=self.args.chr_coord,
            bin_size=self.args.binsize,
            output_path=self.args.output,
            force=self.args.force,
        )


class Probe2Probe(Command):
    """
    Build the matrix of the contacts between probes, and optionally plot it.
    """

    summary = "build the probe × probe contact matrix"

    @staticmethod
    def add_arguments(p):
        r = required_group(p)
        add_oligos(r)
        r.add_argument("-f", "--filtered-table", required=True, metavar="TSV",
                       help="contacts of the probes (made by `filter`)")
        p.add_argument("-o", "--outpath", metavar="TSV", help="output matrix")
        p.add_argument("--normalize", action="store_true",
                       help="divide by the total (fraction_global)")
        add_force(p)
        g = p.add_argument_group("plot")
        g.add_argument("-P", "--plot", action="store_true", help="also plot the matrix")
        g.add_argument("--plot-format", default="pdf", metavar="EXT", help="pdf, png, svg...")
        g.add_argument("--colormap", default="Reds", metavar="CMAP", help="matplotlib colormap")
        g.add_argument("-L", "--log", action="store_true", help="log scale")
        g.add_argument("--vmin", type=float, default=0, metavar="X",
                       help="lowest value of the color scale")
        g.add_argument("--vmax", type=float, metavar="X", help="highest value of the color scale")

    def execute(self):
        from sshicstuff.core import profiles, schemas
        from sshicstuff.core.io import require_exists

        args = self.args
        require_exists(args.filtered_table)
        require_exists(args.oligo_capture)
        matrix_path = profiles.build_probe_matrix(
            filtered_table_path=args.filtered_table,
            oligo_capture_with_frag_path=args.oligo_capture,
            output_path=args.outpath,
            normalization=(schemas.Normalization.FRACTION_GLOBAL if args.normalize
                           else schemas.Normalization.NONE),
            force=args.force,
        )
        if args.plot and matrix_path:
            from sshicstuff import plot

            plot.plot_probe_matrix(
                matrix_path=matrix_path,
                output_path=Path(str(matrix_path).replace(".tsv", f".{args.plot_format}")),
                log_scale=args.log,
                cmap=args.colormap,
                vmin=args.vmin,
                vmax=args.vmax,
            )


class Stats(Command):
    """
    Compute the contact statistics of each probe: cis, trans, per chromosome, capture efficiency.
    """

    summary = "compute the contact statistics of each probe"

    @staticmethod
    def add_arguments(p):
        r = required_group(p)
        add_oligos(r)
        add_chr_coord(r)
        r.add_argument("-m", "--cool", required=True, metavar="COOL",
                       help="fragment-level .cool file of the sample")
        r.add_argument("-p", "--profile", required=True, metavar="TSV",
                       help="fragment-level profile (made by `profile`)")
        p.add_argument("-r", "--cis-range", type=int, default=50_000, metavar="BP",
                       help="cis window around each probe")
        p.add_argument("--balanced", action="store_true",
                       help="count the ICE-balanced contacts of the .cool")
        p.add_argument("-o", "--outdir", metavar="DIR", help="output directory")
        add_force(p)

    def execute(self):
        from sshicstuff.core import stats
        from sshicstuff.core.io import require_exists

        args = self.args
        for path in (args.profile, args.cool, args.chr_coord, args.oligo_capture):
            require_exists(path)
        stats.compute_stats(
            contacts_unbinned_path=args.profile,
            cool_path=args.cool,
            chr_coord_path=args.chr_coord,
            oligo_capture_with_frag_path=args.oligo_capture,
            output_dir=args.outdir,
            cis_range=args.cis_range,
            use_balanced=args.balanced,
            force=args.force,
        )


class Compare(Command):
    """
    Compare the capture efficiency of each probe between a sample and a reference.
    """

    summary = "compare the capture efficiency with a reference"

    @staticmethod
    def add_arguments(p):
        r = required_group(p)
        r.add_argument("-s", "--sample-stats", required=True, metavar="TSV",
                       help="statistics of the sample (made by `stats`)")
        r.add_argument("-r", "--reference-stats", required=True, metavar="TSV",
                       help="statistics of the reference (made by `stats`)")
        r.add_argument("-n", "--name", required=True, help="short name of the reference")
        p.add_argument("-o", "--outdir", metavar="DIR", help="output directory")

    def execute(self):
        from sshicstuff.core import stats
        from sshicstuff.core.io import require_exists

        require_exists(self.args.sample_stats)
        require_exists(self.args.reference_stats)
        stats.compare_capture_efficiency(
            stats_path=self.args.sample_stats,
            reference_stats_path=self.args.reference_stats,
            reference_name=self.args.name,
            output_dir=self.args.outdir,
        )


class Aggregate(Command):
    """
    Average the 4C-like profiles around the centromeres or the telomeres.
    """

    summary = "aggregate profiles around centromeres or telomeres"

    @staticmethod
    def add_arguments(p):
        r = required_group(p)
        add_oligos(r)
        add_chr_coord(r)
        r.add_argument("-p", "--profile", required=True, metavar="TSV",
                       help="rebinned profile (made by `rebin`)")
        landmark = r.add_mutually_exclusive_group(required=True)
        landmark.add_argument("--cen", action="store_true", help="around the centromeres")
        landmark.add_argument("--tel", action="store_true", help="around the telomeres")
        p.add_argument("-w", "--window", type=int, default=150_000, metavar="BP",
                       help="half-window around the landmark")
        p.add_argument("-E", "--exclude", nargs="+", default=[], metavar="CHR",
                       help="chromosomes to exclude")
        p.add_argument("-I", "--inter", action="store_true",
                       help="keep only the inter-chromosomal contacts")
        p.add_argument("-N", "--normalize", action="store_true",
                       help="divide each profile by its total (fraction_viewpoint)")
        p.add_argument("-o", "--outdir", metavar="DIR", help="output directory")
        add_force(p)

    def execute(self):
        from sshicstuff.core import aggregation, schemas
        from sshicstuff.core.io import require_exists

        args = self.args
        for path in (args.profile, args.chr_coord, args.oligo_capture):
            require_exists(path)
        aggregation.aggregate_around_landmark(
            binned_profile_path=args.profile,
            chr_coord_path=args.chr_coord,
            oligo_capture_with_frag_path=args.oligo_capture,
            window_size=args.window,
            landmark="centromeres" if args.cen else "telomeres",
            output_dir=args.outdir,
            excluded_chromosomes=args.exclude,
            inter_only=args.inter,
            normalization=(schemas.Normalization.FRACTION_VIEWPOINT if args.normalize
                           else schemas.Normalization.NONE),
            force=args.force,
        )

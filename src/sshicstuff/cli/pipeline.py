"""The `pipeline` command: the whole analysis of one sample."""

from __future__ import annotations

from sshicstuff.cli.base import Command, add_force, required_group


class Pipeline(Command):
    """
    Run the whole ssHi-C analysis of one sample: association, filtering, dsDNA and ssDNA
    contacts, coverage, profiles, rebinning, statistics and aggregation.
    """

    summary = "run the whole analysis of one sample"

    @staticmethod
    def add_arguments(p):
        r = required_group(p)
        matrix = r.add_mutually_exclusive_group(required=True)
        matrix.add_argument("-m", "--cool", metavar="COOL",
                            help="fragment-level .cool file (preferred)")
        matrix.add_argument("-s", "--sparse", metavar="TXT",
                            help="legacy graal sparse matrix, with --fragments")
        r.add_argument("-c", "--oligo-capture", required=True, metavar="TABLE",
                       help="oligo capture table")
        r.add_argument("-C", "--chr-coord", required=True, metavar="TABLE",
                       help="chromosome coordinates")

        g = p.add_argument_group("legacy graal input")
        g.add_argument("-f", "--fragments", metavar="TXT",
                       help="hicstuff fragment list, required with --sparse")
        g.add_argument("-I", "--info-contigs", metavar="TXT", help="hicstuff info_contigs file")

        g = p.add_argument_group("analysis")
        g.add_argument("-a", "--additional-groups", metavar="TABLE", help="groups of probes to add")
        g.add_argument("-b", "--binning-sizes", type=int, nargs="+", default=[1000], metavar="BP",
                       help="bin sizes of the profiles")
        g.add_argument("-n", "--flanking-number", type=int, default=2, metavar="N",
                       help="fragments to exclude on each side of the dsDNA probes")
        g.add_argument("-r", "--cis-range", type=int, default=50_000, metavar="BP",
                       help="cis window around each probe, for the statistics")
        g.add_argument("-N", "--normalize", action="store_true",
                       help="also write the fraction_viewpoint profiles (not with --balance-input)")
        g.add_argument("--balance-input", action="store_true",
                       help=("ICE-balance the input .cool and build every profile, matrix,"
                             " coverage and statistic from the balanced values"
                             " ('_ice' files, no raw counts)"))
        g.add_argument("--balance-dsdna", action="store_true",
                       help="ICE-balance the dsDNA-only .cool")
        g.add_argument("--balanced-stats", action="store_true",
                       help="count the ICE-balanced contacts in the statistics")

        g = p.add_argument_group("aggregation")
        g.add_argument("-E", "--exclude", nargs="*", default=[], metavar="CHR",
                       help="chromosomes to exclude")
        g.add_argument("--inter", action="store_true",
                       help="keep only the inter-chromosomal contacts")
        g.add_argument("--window-cen", type=int, default=150_000, metavar="BP",
                       help="half-window around the centromeres")
        g.add_argument("--window-telo", type=int, default=15_000, metavar="BP",
                       help="half-window around the telomeres")
        g.add_argument("--bin-cen", type=int, default=10_000, metavar="BP",
                       help="bin size around the centromeres")
        g.add_argument("--bin-telo", type=int, default=1_000, metavar="BP",
                       help="bin size around the telomeres")

        g = p.add_argument_group("output")
        g.add_argument("-o", "--output", metavar="DIR", help="output directory")
        g.add_argument("--copy-inputs", action="store_true",
                       help="copy the input files into the output directory")
        add_force(g)

    def execute(self):
        args = self.args
        if args.sparse and not args.fragments:
            args.parser.error("--fragments is required with --sparse")

        from sshicstuff.core import schemas
        from sshicstuff.core.io import require_exists
        from sshicstuff.core.pipeline import PipelineConfig, run_pipeline

        inputs = [args.oligo_capture, args.chr_coord, args.additional_groups, args.cool]
        if args.sparse:
            inputs += [args.sparse, args.fragments, args.info_contigs]
        for path in inputs:
            if path:
                require_exists(path)

        run_pipeline(PipelineConfig(
            input_cool=args.cool,
            sample_sparse_mat=args.sparse,
            fragments_list=args.fragments,
            info_contigs=args.info_contigs,
            oligo_capture=args.oligo_capture,
            chr_coordinates=args.chr_coord,
            output_dir=args.output,
            additional_groups=args.additional_groups,
            bin_sizes=args.binning_sizes,
            cen_agg_window_size=args.window_cen,
            cen_aggregated_binning=args.bin_cen,
            telo_agg_window_size=args.window_telo,
            telo_agg_binning=args.bin_telo,
            excluded_chr=args.exclude,
            cis_region_size=args.cis_range,
            n_flanking_dsdna=args.flanking_number,
            inter_chr_only=args.inter,
            copy_inputs=args.copy_inputs,
            force=args.force,
            normalization=(schemas.Normalization.FRACTION_VIEWPOINT if args.normalize
                           else schemas.Normalization.NONE),
            balance_input=args.balance_input,
            balance_dsdna=args.balance_dsdna,
            use_balanced_stats=args.balanced_stats,
        ))

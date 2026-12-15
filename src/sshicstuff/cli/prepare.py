"""Commands that prepare the inputs: design, subsample, graal2cool, merge, balance."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

from sshicstuff.cli.base import Command, add_force, required_group


class Design(Command):
    """
    Design the oligos of an ssHi-C experiment with oligo4sshic, and write the modified reference
    genome, the annealing table and the capture table.
    """

    summary = "design oligos and the modified reference genome"
    binary = "oligo4sshic"

    @staticmethod
    def add_arguments(p):
        r = required_group(p)
        r.add_argument("-f", "--genome", required=True, metavar="FASTA", help="reference genome")
        r.add_argument("--outdir", required=True, metavar="DIR", help="output directory")

        g = p.add_argument_group("oligo design (oligo4sshic)")
        g.add_argument("--forward-intervals", metavar="CHR:START-END",
                       help="regions to use on the forward strand, comma-separated (default: all)")
        g.add_argument("--reverse-intervals", metavar="CHR:START-END",
                       help="regions to use on the reverse strand, comma-separated")
        g.add_argument("--site", default="GATC", help="restriction site")
        g.add_argument("--secondary-sites", default="CAATTG,AATATT,GANTC", metavar="SITES",
                       help="sites to disable with SNPs, comma-separated")
        g.add_argument("--size", type=int, default=75, metavar="BP", help="oligo length")
        g.add_argument("--site-start", type=int, default=65, metavar="BP",
                       help="position of the restriction site in the oligo")
        g.add_argument("--no-snp-zone", type=int, default=5, metavar="BP",
                       help="bases kept without SNP after the site and at the end of the oligo")
        g.add_argument("--complementary-size", type=int, default=7, metavar="BP",
                       help="most complementary bases allowed between two oligos")
        g.add_argument("--snp-number", type=int, default=5, metavar="N",
                       help="SNPs added to each oligo")
        g.add_argument("--tries", type=int, default=20, metavar="N",
                       help="runs to find the highest number of oligos")
        g.add_argument("-v", "--verbose", action="store_true", help="verbose oligo4sshic")

        g = p.add_argument_group("genome and capture oligos")
        g.add_argument("--n-artificial-spacer", type=int, default=150, metavar="BP",
                       help="N on each side of the sites of the artificial chromosomes")
        g.add_argument("--capture-size", type=int, default=60, metavar="BP",
                       help="capture oligo length")

        g = p.add_argument_group("output file names")
        g.add_argument("--o4s-output-raw", metavar="FASTA",
                       help="oligos without SNP (default: output_o4s_raw.fa)")
        g.add_argument("--o4s-output-snp", metavar="FASTA",
                       help="oligos with SNPs (default: output_o4s_snp.fa)")
        g.add_argument("--annealing-csv", metavar="CSV",
                       help="annealing oligos (default: annealing_oligo_positions.csv)")
        g.add_argument("--capture-csv", metavar="CSV",
                       help="capture oligos (default: capture_oligo_positions.csv)")

    def execute(self):
        from sshicstuff.core import design
        from sshicstuff.core.io import resolve_path
        from sshicstuff.log import logger

        args = self.args
        outdir = Path(args.outdir).resolve()
        outdir.mkdir(parents=True, exist_ok=True)
        raw = resolve_path(outdir, args.o4s_output_raw, "output_o4s_raw.fa")
        snp = resolve_path(outdir, args.o4s_output_snp, "output_o4s_snp.fa")
        annealing_csv = resolve_path(outdir, args.annealing_csv, "annealing_oligo_positions.csv")
        capture_csv = resolve_path(outdir, args.capture_csv, "capture_oligo_positions.csv")

        if shutil.which(self.binary) is None:
            raise FileNotFoundError(
                f"Binary '{self.binary}' not found in PATH. "
                "Install oligo4sshic and make sure it is on the PATH."
            )

        cmd = [
            self.binary,
            "--fasta", args.genome,
            "--site", args.site,
            "--secondary-sites", args.secondary_sites,
            "--size", str(args.size),
            "--site-start", str(args.site_start),
            "--no-snp-zone", str(args.no_snp_zone),
            "--complementary-size", str(args.complementary_size),
            "--snp-number", str(args.snp_number),
            "--tries", str(args.tries),
            "--output-raw", str(raw),
            "--output-snp", str(snp),
        ]
        if args.forward_intervals:
            cmd += ["--forward-intervals", args.forward_intervals]
        if args.reverse_intervals:
            cmd += ["--reverse-intervals", args.reverse_intervals]
        if args.verbose:
            cmd.append("--verbose")

        logger.info("[Design] Running: %s", " ".join(cmd))
        subprocess.run(cmd, check=True)

        df_annealing = design.edit_genome_reference(
            df_annealing=design.format_annealing_output(raw, snp),
            genome_input=args.genome,
            output_dir=str(outdir),
            enzyme=args.site,
            n_artificial_spacer=args.n_artificial_spacer,
        )
        df_annealing.to_csv(str(annealing_csv), sep=",", index=False)

        df_capture = design.annealing_to_capture(
            df_annealing=df_annealing,
            enzyme=args.site,
            target_length=args.capture_size,
        )
        df_capture.to_csv(str(capture_csv), sep=",", index=False)
        logger.info("[Design] Annealing table → %s", annealing_csv.name)
        logger.info("[Design] Capture table   → %s", capture_csv.name)


class Subsample(Command):
    """
    Draw a fixed number of reads from a FASTQ file with seqtk.
    """

    summary = "subsample a FASTQ file with seqtk"

    @staticmethod
    def add_arguments(p):
        required_group(p).add_argument("-i", "--input", required=True, metavar="FASTQ",
                                       help="FASTQ file to subsample")
        p.add_argument("-n", "--size", type=int, default=4_000_000, metavar="N",
                       help="number of reads to keep")
        p.add_argument("-s", "--seed", type=int, default=100, help="random seed")
        p.add_argument("-c", "--compress", action="store_true", help="compress the output with gzip")
        add_force(p)

    def execute(self):
        from sshicstuff.core import subsample
        from sshicstuff.core.io import require_exists

        require_exists(self.args.input)
        subsample.subsample_fastq(
            input_path=self.args.input,
            seed=self.args.seed,
            size=self.args.size,
            compress=self.args.compress,
            force=self.args.force,
        )


class Graal2Cool(Command):
    """
    Convert a legacy graal sparse matrix to a fragment-level .cool file.
    """

    summary = "convert a legacy graal matrix to a .cool"

    @staticmethod
    def add_arguments(p):
        r = required_group(p)
        r.add_argument("-m", "--sparse", required=True, metavar="TXT", help="graal sparse matrix")
        r.add_argument("-f", "--fragments", required=True, metavar="TXT",
                       help="hicstuff fragment list")
        r.add_argument("-o", "--output", required=True, metavar="COOL", help="output .cool file")
        add_force(p)

    def execute(self):
        from sshicstuff.core import cool
        from sshicstuff.core.io import require_exists

        require_exists(self.args.sparse)
        require_exists(self.args.fragments)
        cool.graal_to_cool(
            sparse_mat_path=self.args.sparse,
            fragments_list_path=self.args.fragments,
            output_path=self.args.output,
            force=self.args.force,
        )


class Merge(Command):
    """
    Merge several .cool files that share the same fragments, by summing their contacts.
    """

    summary = "merge several fragment-level .cool files"

    @staticmethod
    def add_arguments(p):
        r = required_group(p)
        r.add_argument("cools", nargs="+", metavar="COOL", help=".cool files to merge")
        r.add_argument("-o", "--output", required=True, metavar="COOL", help="output .cool file")
        add_force(p)

    def execute(self):
        from sshicstuff.core import cool
        from sshicstuff.core.io import require_exists

        for path in self.args.cools:
            require_exists(path)
        cool.merge_cools(
            cool_paths=self.args.cools,
            output_path=self.args.output,
            force=self.args.force,
        )


class Balance(Command):
    """
    Balance a .cool file (ICE). The weights are written into the file itself.
    """

    summary = "ICE-balance a .cool file, in place"

    @staticmethod
    def add_arguments(p):
        required_group(p).add_argument("-m", "--cool", required=True, metavar="COOL",
                                       help=".cool file to balance")
        p.add_argument("--mad-max", type=int, default=5, metavar="MAD",
                       help="drop bins whose coverage is this many MADs below the median")
        p.add_argument("--min-nnz", type=int, default=10, metavar="N",
                       help="drop bins with fewer nonzero pixels")
        p.add_argument("--min-count", type=int, default=0, metavar="N",
                       help="drop bins with fewer contacts")
        p.add_argument("--ignore-diags", type=int, default=2, metavar="N",
                       help="diagonals to ignore, from the main one")
        p.add_argument("--tol", type=float, default=1e-5, help="convergence threshold")
        p.add_argument("--max-iters", type=int, default=200, metavar="N",
                       help="maximum number of iterations")
        p.add_argument("-F", "--force", action="store_true",
                       help="recompute the weights if they already exist")

    def execute(self):
        from sshicstuff.core import cool
        from sshicstuff.core.io import require_exists

        require_exists(self.args.cool)
        cool.balance_cool(
            cool_path=self.args.cool,
            force=self.args.force,
            mad_max=self.args.mad_max,
            min_nnz=self.args.min_nnz,
            min_count=self.args.min_count,
            ignore_diags=self.args.ignore_diags,
            tol=self.args.tol,
            max_iters=self.args.max_iters,
        )

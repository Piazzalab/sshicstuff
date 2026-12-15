"""Commands on the contacts of a .cool: associate, filter, dsdnaonly, ssdnaonly, coverage."""

from __future__ import annotations

from sshicstuff.cli.base import Command, add_force, required_group


def _add_cool(group) -> None:
    group.add_argument("-m", "--cool", required=True, metavar="COOL",
                       help="fragment-level .cool file")


def _add_oligos(group) -> None:
    group.add_argument("-c", "--oligos-capture", required=True, metavar="TABLE",
                       help="oligo capture table with fragments (made by `associate`)")


class Associate(Command):
    """
    Find the restriction fragment of each oligo, and add it to the oligo capture table.
    """

    summary = "map each oligo to its restriction fragment"

    @staticmethod
    def add_arguments(p):
        r = required_group(p)
        _add_cool(r)
        r.add_argument("-c", "--oligo-capture", required=True, metavar="TABLE",
                       help="oligo capture table (CSV or TSV)")
        p.add_argument("-o", "--output", metavar="TABLE", help="output table")

    def execute(self):
        from sshicstuff.core import contacts
        from sshicstuff.core.io import require_exists

        require_exists(self.args.oligo_capture)
        require_exists(self.args.cool)
        contacts.associate_oligo_to_fragment(
            oligo_capture_path=self.args.oligo_capture,
            cool_path=self.args.cool,
            output_path=self.args.output,
        )


class Filter(Command):
    """
    Keep only the contacts that involve a probe. Writes a filtered .cool, and the table that
    `profile` and `probe2probe` read.
    """

    summary = "keep only the contacts of the probes"

    @staticmethod
    def add_arguments(p):
        r = required_group(p)
        _add_cool(r)
        _add_oligos(r)
        p.add_argument("-o", "--output-cool", metavar="COOL", help="output .cool file")
        p.add_argument("-t", "--output-tsv", metavar="TSV", help="output table")
        add_force(p)

    def execute(self):
        from sshicstuff.core import contacts
        from sshicstuff.core.io import require_exists

        require_exists(self.args.cool)
        require_exists(self.args.oligos_capture)
        contacts.filter_contacts(
            cool_path=self.args.cool,
            oligo_capture_path=self.args.oligos_capture,
            output_cool_path=self.args.output_cool,
            output_tsv_path=self.args.output_tsv,
            force=self.args.force,
        )


class DsdnaOnly(Command):
    """
    Keep only the dsDNA contacts: the fragments of the probes, and those around the dsDNA probes,
    are removed.
    """

    summary = "extract the dsDNA-only contacts"

    @staticmethod
    def add_arguments(p):
        r = required_group(p)
        _add_cool(r)
        _add_oligos(r)
        r.add_argument("-o", "--output-dir", required=True, metavar="DIR", help="output directory")
        p.add_argument("-n", "--flanking-number", type=int, default=2, metavar="N",
                       help="fragments to exclude on each side of the dsDNA probes")
        add_force(p)

    def execute(self):
        from sshicstuff.core import contacts
        from sshicstuff.core.io import require_exists

        require_exists(self.args.cool)
        require_exists(self.args.oligos_capture)
        contacts.extract_dsdna_only(
            cool_path=self.args.cool,
            oligo_capture_with_frag_path=self.args.oligos_capture,
            output_dir=self.args.output_dir,
            n_flanking=self.args.flanking_number,
            force=self.args.force,
        )


class SsdnaOnly(Command):
    """
    Keep only the contacts of the ssDNA probes.
    """

    summary = "extract the ssDNA-only contacts"

    @staticmethod
    def add_arguments(p):
        r = required_group(p)
        _add_cool(r)
        _add_oligos(r)
        r.add_argument("-o", "--output-dir", required=True, metavar="DIR", help="output directory")
        add_force(p)

    def execute(self):
        from sshicstuff.core import contacts
        from sshicstuff.core.io import require_exists

        require_exists(self.args.cool)
        require_exists(self.args.oligos_capture)
        contacts.extract_ssdna_only(
            cool_path=self.args.cool,
            oligo_capture_with_frag_path=self.args.oligos_capture,
            output_dir=self.args.output_dir,
            force=self.args.force,
        )


class Coverage(Command):
    """
    Compute the contact coverage of each fragment or bin, as a bedGraph.
    """

    summary = "compute the coverage per fragment or per bin"

    @staticmethod
    def add_arguments(p):
        _add_cool(required_group(p))
        p.add_argument("-b", "--bin-size", type=int, default=0, metavar="BP",
                       help="bin size, 0 for one value per fragment")
        p.add_argument("-c", "--chr-coord", metavar="TABLE",
                       help="chromosome coordinates, required with --bin-size")
        p.add_argument("--normalize", type=str.lower, default="none", metavar="MODE",
                       choices=["none", "fraction_global", "fraction_viewpoint", "ice_balanced"],
                       help="none, fraction_global or ice_balanced")
        p.add_argument("-o", "--outdir", metavar="DIR", help="output directory")
        add_force(p)

    def execute(self):
        if self.args.bin_size > 0 and not self.args.chr_coord:
            self.args.parser.error("--chr-coord is required with --bin-size")

        from sshicstuff.core import coverage, schemas
        from sshicstuff.core.io import require_exists

        require_exists(self.args.cool)
        if self.args.bin_size > 0:
            require_exists(self.args.chr_coord)
        coverage.compute_coverage(
            cool_path=self.args.cool,
            output_dir=self.args.outdir,
            normalization=schemas.Normalization(self.args.normalize),
            bin_size=self.args.bin_size,
            chromosomes_coord_path=self.args.chr_coord,
            force=self.args.force,
        )

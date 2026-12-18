"""A tiny synthetic ssHi-C sample, small enough for the whole analysis to run in seconds.

Everything the tests know about the data comes from here: change a constant below
and the tests follow.

The genome has two "nuclear" chromosomes, a mitochondrion and the two artificial
chromosomes on which the design step places the ssDNA probes. It is cut into
restriction fragments of random sizes (a fragment-level, variable-bin cooler), and
the contacts are drawn as:

* a background that decays with the distance along each chromosome (every fragment
  gets enough contacts for ICE to keep it);
* a few random inter-chromosomal contacts;
* a strong signal from every probe fragment, towards the whole genome and even more
  towards its own neighbourhood: the captured viewpoints of ssHi-C.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import cooler
import numpy as np
import pandas as pd

SEED = 2026

# name: (length, left arm length or None when the chromosome has no centromere)
CHROMOSOMES = {
    "chr1": (60_000, 20_000),
    "chr2": (40_000, 25_000),
    "mitochondrion": (4_000, None),
    "chr_artificial_ssDNA": (3_000, None),
    "chr_artificial_dsDNA": (3_000, None),
}
FRAGMENT_SIZES = (150, 700)  # min, max fragment size in bp

# name, type, chromosome it sits on, position on it, original chromosome, original position.
# ssDNA probes sit on the artificial ssDNA chromosome, dsDNA probes on the genome itself.
PROBES = [
    ("ss_1", "ss", "chr_artificial_ssDNA", 300, "chr1", 30_000),
    ("ss_2", "ss", "chr_artificial_ssDNA", 1_100, "chr1", 31_000),
    ("ss_3", "ss", "chr_artificial_ssDNA", 1_900, "chr2", 12_000),
    ("ss_4", "ss", "chr_artificial_ssDNA", 2_600, "chr2", 13_000),
    ("ds_1", "ds", "chr1", 45_000, "chr1", 45_000),
    ("ds_2", "ds", "chr2", 30_000, "chr2", 30_000),
]
PROBE_LENGTH = 60

# name, probes, action: the probe groups added as "$name" columns to the profiles.
GROUPS = [
    ("all_ss", ["ss_1", "ss_2", "ss_3", "ss_4"], "average"),
    ("all_ds", ["ds_1", "ds_2"], "sum"),
]

BACKGROUND_REACH = 12      # fragments on each side that get distance-decaying contacts
BACKGROUND_STRENGTH = 30   # mean count of two adjacent fragments
N_TRANS_BACKGROUND = 1_500  # random inter-chromosomal contacts of count 1
PROBE_GENOME_WIDE = 3      # mean count of a probe fragment with any fragment
PROBE_NEIGHBOURHOOD = 40   # mean count of a probe fragment with its neighbours
PROBE_REACH = 10           # neighbours (fragments on each side) of the probe signal


@dataclass
class Sample:
    """The files of the synthetic sample, plus what the tests need to check against."""

    cool: Path              # fragment-level .cool (raw counts, no ICE weights)
    oligo_capture: Path     # capture oligo table, as the design step writes it
    chr_coord: Path         # chromosome coordinates
    groups: Path            # additional probe groups
    sparse: Path            # the same matrix as a legacy graal sparse matrix
    fragments: Path         # and its hicstuff fragment list
    bins: pd.DataFrame      # chrom, start, end (row index = fragment id)
    pixels: pd.DataFrame    # bin1_id, bin2_id, count (upper triangle)

    def probe_fragment(self, probe: str) -> int:
        """Fragment id holding *probe* (the midpoint rule of the associate step)."""
        name, _, chrom, pos, _, _ = next(p for p in PROBES if p[0] == probe)
        mid = pos + PROBE_LENGTH // 2
        on_chrom = self.bins[self.bins["chrom"] == chrom]
        return int(on_chrom[(on_chrom["start"] <= mid) & (on_chrom["end"] > mid)].index[0])


def _cut_fragments(rng: np.random.Generator) -> pd.DataFrame:
    rows = []
    for chrom, (length, _) in CHROMOSOMES.items():
        start = 0
        while start < length:
            end = min(start + int(rng.integers(*FRAGMENT_SIZES)), length)
            rows.append((chrom, start, end))
            start = end
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def _draw_contacts(rng: np.random.Generator, bins: pd.DataFrame, probe_frags: list[int]):
    n = len(bins)
    chrom = bins["chrom"].to_numpy()
    counts: dict[tuple[int, int], int] = {}

    def add(i: int, j: int, c: int) -> None:
        if c > 0:
            key = (min(i, j), max(i, j))
            counts[key] = counts.get(key, 0) + int(c)

    for i in range(n):
        for d in range(BACKGROUND_REACH + 1):
            j = i + d
            if j < n and chrom[j] == chrom[i]:
                add(i, j, rng.poisson(BACKGROUND_STRENGTH / (1 + d)) + 1)

    for _ in range(N_TRANS_BACKGROUND):
        i, j = rng.integers(0, n, size=2)
        if chrom[i] != chrom[j]:
            add(i, j, 1)

    for p in probe_frags:
        for j in range(n):
            add(p, j, rng.poisson(PROBE_GENOME_WIDE))
        for j in range(max(0, p - PROBE_REACH), min(n, p + PROBE_REACH + 1)):
            if chrom[j] == chrom[p]:
                add(p, j, rng.poisson(PROBE_NEIGHBOURHOOD))

    pixels = pd.DataFrame(
        [(i, j, c) for (i, j), c in sorted(counts.items())],
        columns=["bin1_id", "bin2_id", "count"],
    )
    return pixels


def _oligo_table(bins: pd.DataFrame) -> pd.DataFrame:
    rng = np.random.default_rng(SEED + 1)
    rows = []
    for name, ptype, chrom, pos, chr_ori, pos_ori in PROBES:
        sequence = "".join(rng.choice(list("ACGT"), size=PROBE_LENGTH))
        rows.append({
            "chr": chrom, "start": pos, "end": pos + PROBE_LENGTH,
            "chr_ori": chr_ori, "start_ori": pos_ori, "stop_ori": pos_ori + PROBE_LENGTH,
            "type": ptype, "name": name, "sequence": sequence,
        })
    return pd.DataFrame(rows)


def build_sample(directory: Path) -> Sample:
    """Write the synthetic sample into *directory* and return its description."""
    directory.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    bins = _cut_fragments(rng)

    oligos = _oligo_table(bins)
    oligo_path = directory / "capture_oligo_positions.csv"
    oligos.to_csv(oligo_path, index=False)

    sample = Sample(
        cool=directory / "sample.cool",
        oligo_capture=oligo_path,
        chr_coord=directory / "chr_coordinates.tsv",
        groups=directory / "probe_groups.tsv",
        sparse=directory / "sample_abs_fragments_contacts.txt",
        fragments=directory / "sample_fragments_list.txt",
        bins=bins,
        pixels=pd.DataFrame(),
    )
    probe_frags = [sample.probe_fragment(p[0]) for p in PROBES]
    assert len(set(probe_frags)) == len(PROBES), "two probes share a fragment: move one"
    for (_, _, _, pos, _, _), frag in zip(PROBES, probe_frags):
        # On a fragment boundary, associate and filter would disagree on the fragment.
        assert bins.loc[frag, "start"] != pos + PROBE_LENGTH // 2, "probe midpoint on a boundary"
    sample.pixels = _draw_contacts(rng, bins, probe_frags)

    cooler.create_cooler(str(sample.cool), bins=bins, pixels=sample.pixels, ordered=True)

    coords = pd.DataFrame([
        {
            "chr": chrom, "length": length,
            "left_arm_length": left if left is not None else "",
            "right_arm_length": length - left if left is not None else "",
        }
        for chrom, (length, left) in CHROMOSOMES.items()
    ])
    coords.to_csv(sample.chr_coord, sep="\t", index=False)

    pd.DataFrame(
        [(name, ",".join(probes), action) for name, probes, action in GROUPS],
        columns=["name", "probes", "action"],
    ).to_csv(sample.groups, sep="\t", index=False)

    # Legacy graal input: header row "n_frags n_frags n_lines", then frag_a frag_b count.
    with open(sample.sparse, "w") as fh:
        fh.write(f"{len(bins)}\t{len(bins)}\t{len(sample.pixels)}\n")
        sample.pixels.to_csv(fh, sep="\t", header=False, index=False)
    frag_list = bins.rename(columns={"start": "start_pos", "end": "end_pos"})
    frag_list.insert(0, "id", np.arange(1, len(bins) + 1))
    frag_list["size"] = frag_list["end_pos"] - frag_list["start_pos"]
    frag_list["gc_content"] = 0.4
    frag_list.to_csv(sample.fragments, sep="\t", index=False)

    return sample

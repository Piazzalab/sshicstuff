"""The analysis, step by step, in the order of examples/scripts/C01 ... C11.

Each step is a fixture that runs the core function once (like one bash script) and
hands its output to the next steps; the tests below it check that output against
what the synthetic sample (sample_data.py) holds. A step's number is its script's.

To follow a step, read its fixture then its tests; to change one, edit it here.
"""

from __future__ import annotations

import shutil

import cooler
import numpy as np
import pandas as pd
import pytest

from sample_data import CHROMOSOMES, GROUPS, PROBES
from sshicstuff.core import aggregation, contacts, coverage, profiles, schemas, stats
from sshicstuff.core.cool import balance_cool, graal_to_cool, merge_cools

SS_PROBES = [p[0] for p in PROBES if p[1] == "ss"]
DS_PROBES = [p[0] for p in PROBES if p[1] == "ds"]
N_FLANKING = 2
BIN_SIZES = [1_000, 10_000]
CIS_RANGE = 5_000
CEN_WINDOW, CEN_BIN = 10_000, 1_000
TELO_WINDOW, TELO_BIN = 5_000, 1_000


# --------------------------------------------------------------------------- #
# Helpers: what the sample's pixels say, computed independently of sshicstuff
# --------------------------------------------------------------------------- #

def touching(pixels: pd.DataFrame, frags) -> pd.Series:
    """Mask of the pixels with at least one bin in *frags*."""
    frags = set(frags)
    return pixels["bin1_id"].isin(frags) | pixels["bin2_id"].isin(frags)


def fragment_coverage(pixels: pd.DataFrame, frag: int) -> float:
    """Sum of the contacts of *frag*, its self-contact counted on both sides."""
    return float(pixels.loc[pixels["bin1_id"] == frag, "count"].sum()
                 + pixels.loc[pixels["bin2_id"] == frag, "count"].sum())


def read_bedgraph(path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", header=None, names=["chr", "start", "end", "count"])


def read_pixels(path) -> pd.DataFrame:
    return cooler.Cooler(str(path)).pixels()[:]


@pytest.fixture(scope="module")
def outdir(tmp_path_factory):
    return tmp_path_factory.mktemp("analysis")


@pytest.fixture(scope="module")
def probe_frags(sample) -> dict[str, int]:
    return {p[0]: sample.probe_fragment(p[0]) for p in PROBES}


# --------------------------------------------------------------------------- #
# 00 — The input cooler
# --------------------------------------------------------------------------- #

def test_00_input_is_a_fragment_level_cooler(sample):
    clr = cooler.Cooler(str(sample.cool))
    assert clr.binsize is None  # variable bins: one per restriction fragment
    assert list(clr.chromnames) == list(CHROMOSOMES)
    assert clr.info["sum"] == sample.pixels["count"].sum()


# --------------------------------------------------------------------------- #
# 01 — Associate each probe with the fragment that holds it
# --------------------------------------------------------------------------- #

@pytest.fixture(scope="module")
def associated(sample, outdir):
    return contacts.associate_oligo_to_fragment(
        oligo_capture_path=sample.oligo_capture,
        cool_path=sample.cool,
        output_path=outdir / "capture_oligo_positions_fragments_associated.csv",
    )


def test_01_associate_finds_the_fragment_of_each_probe(associated, probe_frags):
    df = pd.read_csv(associated)
    assert list(df["name"]) == [p[0] for p in PROBES]
    assert dict(zip(df["name"], df["fragment"])) == probe_frags
    mid = df["start"] + (df["end"] - df["start"]) / 2
    assert ((df["fragment_start"] <= mid) & (mid < df["fragment_end"])).all()


# --------------------------------------------------------------------------- #
# 02 — dsDNA-only cooler: without the probes and the dsDNA probes' flanks
# --------------------------------------------------------------------------- #

@pytest.fixture(scope="module")
def dsdna_cool(sample, associated, outdir):
    return contacts.extract_dsdna_only(
        cool_path=sample.cool, oligo_capture_with_frag_path=associated,
        output_dir=outdir, n_flanking=N_FLANKING,
    )


def test_02_dsdna_only_drops_probes_and_flanks(sample, dsdna_cool, probe_frags):
    excluded = set(probe_frags.values())
    for probe in DS_PROBES:
        f = probe_frags[probe]
        excluded |= {f + k for k in range(-N_FLANKING, N_FLANKING + 1)}

    kept = read_pixels(dsdna_cool)
    assert not touching(kept, excluded).any()
    expected = sample.pixels.loc[~touching(sample.pixels, excluded), "count"].sum()
    assert kept["count"].sum() == expected


# --------------------------------------------------------------------------- #
# 03 — ssDNA-only coolers: ssDNA <-> anything, and ssDNA <-> ssDNA
# --------------------------------------------------------------------------- #

@pytest.fixture(scope="module")
def ssdna_cools(sample, associated, outdir):
    ss2ss, ss2all = contacts.extract_ssdna_only(
        cool_path=sample.cool, oligo_capture_with_frag_path=associated, output_dir=outdir,
    )
    return ss2ss, ss2all


def test_03_ssdna_only_keeps_the_ssdna_probe_pixels(sample, ssdna_cools, probe_frags):
    ss2ss, ss2all = ssdna_cools
    ss = {probe_frags[p] for p in SS_PROBES}
    px = sample.pixels

    both = px["bin1_id"].isin(ss) & px["bin2_id"].isin(ss)
    assert read_pixels(ss2ss)["count"].sum() == px.loc[both, "count"].sum()
    assert read_pixels(ss2all)["count"].sum() == px.loc[touching(px, ss), "count"].sum()


# --------------------------------------------------------------------------- #
# 04 — Coverage: contacts per fragment, or per bin
# --------------------------------------------------------------------------- #

def test_04_coverage_per_fragment_counts_each_contact_on_both_sides(sample, outdir):
    path = coverage.compute_coverage(cool_path=sample.cool, output_dir=outdir, force=True)
    assert path.name == "sample_coverage.counts.fragment_level.bedgraph"
    df = read_bedgraph(path)
    assert df["count"].sum() == 2 * sample.pixels["count"].sum()
    f = sample.probe_fragment("ds_1")
    row = df[(df["chr"] == "chr1") & (df["start"] == sample.bins.loc[f, "start"])]
    assert row["count"].item() == fragment_coverage(sample.pixels, f)


def test_04_coverage_per_bin_keeps_the_total(sample, outdir):
    path = coverage.compute_coverage(
        cool_path=sample.cool, output_dir=outdir, bin_size=5_000,
        chromosomes_coord_path=sample.chr_coord, force=True,
    )
    df = read_bedgraph(path)
    assert (df["start"] % 5_000 == 0).all()
    assert df["count"].sum() == pytest.approx(2 * sample.pixels["count"].sum())


def test_04_coverage_fraction_global_sums_to_one(sample, outdir):
    path = coverage.compute_coverage(
        cool_path=sample.cool, output_dir=outdir, force=True,
        normalization=schemas.Normalization.FRACTION_GLOBAL,
    )
    assert read_bedgraph(path)["count"].sum() == pytest.approx(1, abs=1e-5)


def test_04_coverage_ice_needs_weights(sample, outdir):
    with pytest.raises(ValueError, match="weight"):
        coverage.compute_coverage(
            cool_path=sample.cool, output_dir=outdir, force=True,
            normalization=schemas.Normalization.ICE_BALANCED,
        )


# --------------------------------------------------------------------------- #
# Balance — ICE weights, written into the cooler
# --------------------------------------------------------------------------- #

@pytest.fixture(scope="module")
def balanced_cool(sample, tmp_path_factory):
    path = tmp_path_factory.mktemp("balanced") / "sample.cool"
    shutil.copy(sample.cool, path)
    return balance_cool(path)


def test_balance_equalises_the_rows(balanced_cool):
    clr = cooler.Cooler(str(balanced_cool))
    assert "weight" in clr.bins().columns
    m = np.nan_to_num(clr.matrix(balance=True)[:])
    i, j = np.indices(m.shape)
    m[abs(i - j) < 2] = 0  # ICE ignores the first two diagonals (ignore_diags=2)
    kept = ~np.isnan(clr.bins()["weight"][:].to_numpy())
    row_sums = m.sum(axis=1)[kept]
    assert row_sums.std() / row_sums.mean() < 1e-3


def test_balance_keeps_existing_weights_without_force(balanced_cool):
    before = cooler.Cooler(str(balanced_cool)).bins()["weight"][:]
    balance_cool(balanced_cool)
    pd.testing.assert_series_equal(cooler.Cooler(str(balanced_cool)).bins()["weight"][:], before)


# --------------------------------------------------------------------------- #
# 05 — Filter: the pixels touching a probe, as a cool and as a joined TSV
# --------------------------------------------------------------------------- #

@pytest.fixture(scope="module")
def filtered(sample, associated, outdir):
    cool, tsv = contacts.filter_contacts(
        cool_path=sample.cool, oligo_capture_path=associated,
        output_cool_path=outdir / "sample_filtered.cool",
        output_tsv_path=outdir / "sample_filtered.tsv",
    )
    return cool, tsv


def test_05_filter_keeps_every_pixel_touching_a_probe(sample, filtered, probe_frags):
    cool, tsv = filtered
    df = pd.read_csv(tsv, sep="\t")
    expected = sample.pixels.loc[touching(sample.pixels, probe_frags.values()), "count"].sum()

    assert (df["frag_a"].isin(probe_frags.values()) | df["frag_b"].isin(probe_frags.values())).all()
    assert df["contacts"].sum() == expected
    assert read_pixels(cool)["count"].sum() == expected


def test_05_filter_tsv_names_the_probe_side(filtered, probe_frags):
    df = pd.read_csv(filtered[1], sep="\t")
    frag_to_probe = {f: p for p, f in probe_frags.items()}
    a = df.dropna(subset=["name_a"])
    assert (a["frag_a"].map(frag_to_probe) == a["name_a"]).all()


def test_05_filter_balanced_writes_ice_values(sample, associated, balanced_cool, tmp_path):
    cool, tsv = contacts.filter_contacts(
        cool_path=balanced_cool, oligo_capture_path=associated,
        output_cool_path=tmp_path / "f.cool", output_tsv_path=tmp_path / "f.tsv", balance=True,
    )
    df = pd.read_csv(tsv, sep="\t")
    w = cooler.Cooler(str(balanced_cool)).bins()["weight"][:].to_numpy()
    raw = sample.pixels.set_index(["bin1_id", "bin2_id"])["count"]
    expected = raw.loc[list(zip(df["frag_a"], df["frag_b"]))].to_numpy() * w[df["frag_a"]] * w[df["frag_b"]]

    assert df["contacts"].notna().all()
    np.testing.assert_allclose(df["contacts"], expected)
    # The filtered cool keeps the raw counts (and the weights, inherited).
    assert np.issubdtype(read_pixels(cool)["count"].dtype, np.integer)


# --------------------------------------------------------------------------- #
# 06 — Probe x probe matrix
# --------------------------------------------------------------------------- #

def test_06_probe_matrix_is_symmetric_and_matches_the_pixels(sample, associated, filtered,
                                                             probe_frags, outdir):
    profiles.build_probe_matrix(
        filtered_table_path=filtered[1], oligo_capture_with_frag_path=associated,
        output_path=outdir / "sample_probe_matrix.tsv",
    )
    m = pd.read_csv(outdir / "sample_probe_matrix.tsv", sep="\t", index_col=0)
    names = [p[0] for p in PROBES]
    assert list(m.index) == names and list(m.columns) == names
    np.testing.assert_array_equal(m.to_numpy(), m.to_numpy().T)

    a, b = sorted((probe_frags["ss_1"], probe_frags["ss_2"]))
    px = sample.pixels
    expected = px.loc[(px["bin1_id"] == a) & (px["bin2_id"] == b), "count"].sum()
    assert m.loc["ss_1", "ss_2"] == expected
    assert (outdir / "sample_probe_matrix.cool").exists()


# --------------------------------------------------------------------------- #
# 07 — Fragment-level 4C-like profiles (one column per probe fragment)
# --------------------------------------------------------------------------- #

@pytest.fixture(scope="module")
def profile(sample, associated, filtered, outdir):
    path = outdir / "sample_0kb_profile_contacts.tsv"
    profiles.build_profile(
        filtered_table_path=filtered[1], oligo_capture_with_frag_path=associated,
        chromosomes_coord_path=sample.chr_coord, output_path=path,
        additional_groups_path=sample.groups,
        normalization=schemas.Normalization.FRACTION_VIEWPOINT,
    )
    return path


def test_07_profile_column_holds_all_the_contacts_of_its_probe(sample, profile, probe_frags):
    df = pd.read_csv(profile, sep="\t")
    for probe, frag in probe_frags.items():
        assert df[str(frag)].sum() == fragment_coverage(sample.pixels, frag), probe


def test_07_profile_adds_the_probe_groups(profile, probe_frags):
    df = pd.read_csv(profile, sep="\t")
    for name, probes, action in GROUPS:
        cols = [str(probe_frags[p]) for p in probes]
        expected = df[cols].mean(axis=1) if action == "average" else df[cols].sum(axis=1)
        np.testing.assert_allclose(df["$" + name], expected)


def test_07_frequencies_profile_sums_to_one_per_probe(profile, probe_frags):
    df = pd.read_csv(str(profile).replace("contacts", "frequencies"), sep="\t")
    for frag in probe_frags.values():
        assert df[str(frag)].sum() == pytest.approx(1)


# --------------------------------------------------------------------------- #
# 08 — Rebin the profiles to fixed-size bins
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("bin_size", BIN_SIZES)
def test_08_rebin_keeps_each_probe_total(profile, sample, probe_frags, bin_size):
    path = profiles.rebin_profile(
        contacts_unbinned_path=profile, chromosomes_coord_path=sample.chr_coord,
        bin_size=bin_size, force=True,
    )
    assert path.name == f"sample_{bin_size // 1000}kb_profile_contacts.tsv"
    df, df0 = pd.read_csv(path, sep="\t"), pd.read_csv(profile, sep="\t")

    assert (df["chr_bins"] % bin_size == 0).all()
    assert len(df) == sum(length // bin_size + 1 for length, _ in CHROMOSOMES.values())
    for frag in probe_frags.values():
        assert df[str(frag)].sum() == pytest.approx(df0[str(frag)].sum())


@pytest.fixture(scope="module")
def binned(profile, sample):
    """The 1 kb frequencies profile, the input of the aggregation scripts."""
    freq = str(profile).replace("contacts", "frequencies")
    return profiles.rebin_profile(
        contacts_unbinned_path=freq, chromosomes_coord_path=sample.chr_coord, bin_size=1_000,
    )


# --------------------------------------------------------------------------- #
# 09 — Per-probe statistics, and the comparison with a reference
# --------------------------------------------------------------------------- #

@pytest.fixture(scope="module")
def statistics(sample, associated, profile, outdir):
    paths = stats.compute_stats(
        contacts_unbinned_path=profile, cool_path=sample.cool, chr_coord_path=sample.chr_coord,
        oligo_capture_with_frag_path=associated, output_dir=outdir, cis_range=CIS_RANGE,
    )
    return paths[0]


def test_09_stats_one_row_per_probe_with_consistent_ratios(statistics, sample, profile,
                                                           probe_frags):
    df = pd.read_csv(statistics, sep="\t").set_index("probe")
    prof = pd.read_csv(profile, sep="\t")
    px = sample.pixels
    assert list(df.index) == [p[0] for p in PROBES]

    for probe, frag in probe_frags.items():
        row = df.loc[probe]
        assert row["contacts"] == prof[str(frag)].sum()
        own = px.loc[touching(px, [frag]), "count"].sum()
        assert row["coverage_over_hic_contacts"] == pytest.approx(own / px["count"].sum())
        assert row["cis"] + row["trans"] == pytest.approx(1)
        assert 0 <= row["inter_chr"] <= 1 and 0 <= row["intra_chr"] <= 1
    assert df.loc[DS_PROBES, "dsdna_norm_capture_efficiency"].mean() == pytest.approx(1)


def test_09_stats_balanced_uses_the_ice_total(sample, associated, profile, balanced_cool,
                                              tmp_path):
    path = stats.compute_stats(
        contacts_unbinned_path=profile, cool_path=balanced_cool, chr_coord_path=sample.chr_coord,
        oligo_capture_with_frag_path=associated, output_dir=tmp_path, use_balanced=True,
        suffix="_ice",
    )[0]
    assert path.name == "sample_ice_statistics.tsv"
    df = pd.read_csv(path, sep="\t")
    clr = cooler.Cooler(str(balanced_cool))
    w = clr.bins()["weight"][:].to_numpy()
    px = sample.pixels
    total = np.nansum(px["count"] * w[px["bin1_id"]] * w[px["bin2_id"]])
    f = sample.probe_fragment("ds_1")
    own = px[touching(px, [f])]
    expected = np.nansum(own["count"] * w[own["bin1_id"]] * w[own["bin2_id"]]) / total
    assert df.set_index("probe").loc["ds_1", "coverage_over_hic_contacts"] == pytest.approx(expected)


def test_09_compare_with_itself_gives_ratio_one(statistics, tmp_path):
    path = stats.compare_capture_efficiency(statistics, statistics, "self", output_dir=tmp_path)
    df = pd.read_csv(path, sep="\t").set_index("probe")
    assert df.loc[DS_PROBES, "ratio_vs_self"].tolist() == pytest.approx([1, 1])


# --------------------------------------------------------------------------- #
# 10, 11 — Aggregate the profiles around the centromeres and the telomeres
# --------------------------------------------------------------------------- #

def test_10_aggregate_centromeres(binned, sample, associated, outdir, probe_frags):
    out = aggregation.aggregate_around_landmark(
        binned_profile_path=binned, chr_coord_path=sample.chr_coord,
        oligo_capture_with_frag_path=associated, window_size=CEN_WINDOW,
        landmark="centromeres", output_dir=outdir, inter_only=False,
        normalization=schemas.Normalization.FRACTION_VIEWPOINT,
    )
    prefix = "sample_1kb_profile_frequencies_agg_on_cen_norm"
    mean = pd.read_csv(out / f"{prefix}_mean.tsv", sep="\t")
    for stat in ("std", "median"):
        assert (out / f"{prefix}_{stat}.tsv").exists()
    # Positions are relative to the centromere and stay in the window.
    assert mean["chr_bins"].min() >= -CEN_WINDOW - CEN_BIN
    assert mean["chr_bins"].max() <= CEN_WINDOW
    assert 0 in mean["chr_bins"].tolist()
    # Only the chromosomes with a centromere are aggregated.
    per_chr = pd.read_csv(out / f"{prefix}_{probe_frags['ds_1']}_per_chr.tsv", sep="\t")
    assert sorted(per_chr.columns[1:]) == sorted(c for c, (_, left) in CHROMOSOMES.items() if left)


def test_11_aggregate_telomeres(binned, sample, associated, outdir):
    out = aggregation.aggregate_around_landmark(
        binned_profile_path=binned, chr_coord_path=sample.chr_coord,
        oligo_capture_with_frag_path=associated, window_size=TELO_WINDOW,
        landmark="telomeres", output_dir=outdir, inter_only=False,
    )
    mean = pd.read_csv(out / "sample_1kb_profile_frequencies_agg_on_telo_mean.tsv", sep="\t")
    # Distance to the closest telomere, in the window.
    assert mean["chr_bins"].min() == 0
    assert mean["chr_bins"].max() <= TELO_WINDOW + TELO_BIN


def test_aggregate_inter_only_masks_the_probe_own_chromosome(binned, sample, associated,
                                                              tmp_path, probe_frags):
    out = aggregation.aggregate_around_landmark(
        binned_profile_path=binned, chr_coord_path=sample.chr_coord,
        oligo_capture_with_frag_path=associated, window_size=CEN_WINDOW,
        landmark="centromeres", output_dir=tmp_path, inter_only=True,
    )
    per_chr = pd.read_csv(
        out / f"sample_1kb_profile_frequencies_agg_on_cen_inter_{probe_frags['ds_1']}_per_chr.tsv",
        sep="\t", index_col=0,
    )
    # ds_1 is on chr1: its contacts with chr1 are masked, chr1 drops out of the table.
    assert "chr1" not in per_chr.columns
    assert per_chr["chr2"].sum() > 0


# --------------------------------------------------------------------------- #
# Other inputs: merging samples, legacy graal matrices
# --------------------------------------------------------------------------- #

def test_merge_sums_the_counts(sample, tmp_path):
    path = merge_cools([sample.cool, sample.cool], tmp_path / "merged.cool")
    assert read_pixels(path)["count"].sum() == 2 * sample.pixels["count"].sum()


def test_graal_to_cool_rebuilds_the_same_matrix(sample, tmp_path):
    path = graal_to_cool(sample.sparse, sample.fragments, tmp_path / "from_graal.cool")
    clr = cooler.Cooler(str(path))
    pd.testing.assert_frame_equal(
        clr.bins()[:][["chrom", "start", "end"]], sample.bins, check_dtype=False,
        check_categorical=False,
    )
    pd.testing.assert_frame_equal(clr.pixels()[:], sample.pixels, check_dtype=False)

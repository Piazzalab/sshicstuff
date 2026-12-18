"""The whole pipeline (examples/scripts/C12), on the synthetic sample, raw and ICE-balanced.

Each fixture runs one pipeline configuration once; the tests check the files it wrote
and a few values against the step-by-step results of test_analysis.py.
"""

from __future__ import annotations

import logging
import shutil

import cooler
import numpy as np
import pandas as pd
import pytest

from sample_data import PROBES
from sshicstuff.core import schemas
from sshicstuff.core.pipeline import PipelineConfig, run_pipeline

BIN_SIZES = [1_000, 10_000]


def run(sample, tmp_path, **options):
    """Run the pipeline on a private copy of the sample cool; return the output directory."""
    cool = tmp_path / "sample.cool"
    if not cool.exists():
        shutil.copy(sample.cool, cool)
    outdir = tmp_path / "out"
    run_pipeline(PipelineConfig(
        input_cool=str(cool),
        oligo_capture=str(sample.oligo_capture),
        chr_coordinates=str(sample.chr_coord),
        additional_groups=str(sample.groups),
        output_dir=str(outdir),
        bin_sizes=BIN_SIZES,
        cen_agg_window_size=10_000, cen_aggregated_binning=1_000,
        telo_agg_window_size=5_000, telo_agg_binning=1_000,
        cis_region_size=5_000,
        copy_inputs=False,
        **options,
    ))
    return outdir


def files(outdir) -> set[str]:
    """Names of the files written directly in *outdir* (not in aggregates/)."""
    return {p.name for p in outdir.iterdir() if p.is_file()}


def probe_columns(sample) -> list[str]:
    return [str(sample.probe_fragment(p[0])) for p in PROBES]


VIEWPOINT = {"normalization": schemas.Normalization.FRACTION_VIEWPOINT}


@pytest.fixture(scope="module")
def raw(sample, tmp_path_factory):
    return run(sample, tmp_path_factory.mktemp("raw"), **VIEWPOINT)


@pytest.fixture(scope="module")
def ice(sample, tmp_path_factory):
    return run(sample, tmp_path_factory.mktemp("ice"), balance_input=True)


# --------------------------------------------------------------------------- #
# Raw counts
# --------------------------------------------------------------------------- #

def test_raw_writes_contacts_and_frequencies(raw):
    names = files(raw)
    expected = {
        "sample_filtered.tsv", "sample_filtered.cool", "sample_probe_matrix.tsv",
        "sample_0kb_profile_contacts.tsv", "sample_0kb_profile_frequencies.tsv",
        "sample_dsdna_only.cool", "sample_ssdna_only.cool", "sample_ssdna_to_ssdna_only.cool",
        "sample_coverage.counts.fragment_level.bedgraph", "sample_statistics.tsv",
    }
    for size in BIN_SIZES:
        expected |= {f"sample_{size // 1000}kb_profile_{kind}.tsv"
                     for kind in ("contacts", "frequencies")}
    assert expected <= names
    assert not any("ice" in n for n in names)


def test_raw_profile_is_counts(raw, sample):
    df = pd.read_csv(raw / "sample_0kb_profile_contacts.tsv", sep="\t")
    cols = probe_columns(sample)
    np.testing.assert_array_equal(df[cols], df[cols].round())


def test_raw_rebinned_profiles_keep_the_totals(raw, sample):
    cols = probe_columns(sample)
    total = pd.read_csv(raw / "sample_0kb_profile_contacts.tsv", sep="\t")[cols].sum()
    for size in BIN_SIZES:
        df = pd.read_csv(raw / f"sample_{size // 1000}kb_profile_contacts.tsv", sep="\t")
        np.testing.assert_allclose(df[cols].sum(), total)


def test_raw_aggregates_use_the_frequencies(raw):
    for landmark, short in (("centromeres", "cen"), ("telomeres", "telo")):
        mean = raw / "aggregates" / landmark / f"sample_1kb_profile_frequencies_agg_on_{short}_norm_mean.tsv"
        assert mean.exists(), mean


def test_raw_without_normalize_writes_no_frequencies(sample, tmp_path):
    outdir = run(sample, tmp_path)
    assert not any("frequencies" in n for n in files(outdir))


# --------------------------------------------------------------------------- #
# --balance-input: ICE values everywhere, no counts
# --------------------------------------------------------------------------- #

def test_ice_writes_no_counts(ice):
    names = files(ice)
    assert {"sample_0kb_profile_ice.tsv", "sample_1kb_profile_ice.tsv", "sample_filtered_ice.tsv",
            "sample_probe_matrix_ice.tsv", "sample_ice_statistics.tsv",
            "sample_coverage.ice_balanced.fragment_level.bedgraph"} <= names
    for word in ("counts", "contacts", "frequencies"):
        assert not [n for n in names if word in n], word
    aggregates = {p.name for p in (ice / "aggregates").rglob("*.tsv")}
    assert aggregates and all("profile_ice_agg" in n for n in aggregates)


def test_ice_profile_holds_balanced_values(ice, sample):
    w = cooler.Cooler(str(ice.parent / "sample.cool")).bins()["weight"][:].to_numpy()
    px = sample.pixels
    balanced = px["count"] * w[px["bin1_id"]] * w[px["bin2_id"]]
    df = pd.read_csv(ice / "sample_0kb_profile_ice.tsv", sep="\t")
    for col in probe_columns(sample):
        f = int(col)
        expected = np.nansum(balanced[px["bin1_id"] == f]) + np.nansum(balanced[px["bin2_id"] == f])
        assert df[col].sum() == pytest.approx(expected)


def test_ice_ignores_normalize_with_a_warning(sample, tmp_path, caplog):
    with caplog.at_level(logging.WARNING):
        outdir = run(sample, tmp_path, balance_input=True, **VIEWPOINT)
    assert "--normalize is ignored" in caplog.text
    assert not any("frequencies" in n for n in files(outdir))


def test_raw_then_ice_in_the_same_directory(sample, tmp_path):
    """An ICE run after a raw one must not reuse the raw files (the overwrite guards)."""
    run(sample, tmp_path)
    outdir = run(sample, tmp_path, balance_input=True)
    raw = pd.read_csv(outdir / "sample_0kb_profile_contacts.tsv", sep="\t")
    ice = pd.read_csv(outdir / "sample_0kb_profile_ice.tsv", sep="\t")
    col = probe_columns(sample)[0]
    assert ice[col].sum() < raw[col].sum() / 10


# --------------------------------------------------------------------------- #
# Legacy input: a graal sparse matrix and its fragment list
# --------------------------------------------------------------------------- #

def test_graal_input_gives_the_same_profile(sample, raw, tmp_path):
    outdir = tmp_path / "out"
    run_pipeline(PipelineConfig(
        sample_sparse_mat=str(sample.sparse), fragments_list=str(sample.fragments),
        oligo_capture=str(sample.oligo_capture), chr_coordinates=str(sample.chr_coord),
        additional_groups=str(sample.groups), output_dir=str(outdir),
        bin_sizes=[1_000], copy_inputs=False,
    ))
    [profile] = outdir.glob("*_0kb_profile_contacts.tsv")
    cols = probe_columns(sample)
    pd.testing.assert_frame_equal(
        pd.read_csv(profile, sep="\t")[cols],
        pd.read_csv(raw / "sample_0kb_profile_contacts.tsv", sep="\t")[cols],
    )

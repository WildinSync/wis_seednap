"""Unit tests for the control-decontamination CleaningProcessor.

Pins the batch rules: a blank with a batch value cleans only the samples of that batch, a
blank without one cleans every sample, a sample without one is cleaned by every blank, and
no batches at all means every blank cleans every sample. ``subtract`` removes the largest
applicable blank count (never below 0); ``remove_all`` zeroes the OTU. Every edge (orphan
control, zero controls, unmatched batch) is warned, not silent.
"""

import logging

import pandas as pd
import pytest

from seednap.config.manifest import SampleManifest, SampleManifestRow
from seednap.steps.cleaning import CleaningProcessor, read_batch_column


def _sample(ev, ext=None):
    return SampleManifestRow(eventID=ev, seq_run_id="run1", samp_category="sample",
                             eventDate="2025-01-01", extraction_ID=ext)


def _neg(ev, neg_type, ext=None):
    return SampleManifestRow(eventID=ev, seq_run_id="run1", samp_category="negative control",
                             neg_cont_type=neg_type, extraction_ID=ext)


def _pos(ev, ext=None):
    return SampleManifestRow(eventID=ev, seq_run_id="run1", samp_category="positive control",
                             pos_cont_type="other: positive/mock control", extraction_ID=ext)


@pytest.fixture
def manifest():
    return SampleManifest(rows=[
        _sample("S1"), _sample("S2"), _sample("S3"),
        _neg("Bext1", "extraction negative"),
        _neg("Bpcr", "PCR negative"),
    ])


@pytest.fixture
def batches():
    # Bext1 belongs to batch EXP1; Bpcr has no batch, so it cleans every sample.
    return {"S1": "EXP1", "S2": "EXP1", "S3": "EXP2", "Bext1": "EXP1", "Bpcr": None}


@pytest.fixture
def abundance():
    # O1 in the PCR blank (no batch); O2 in the EXP1 blank; O3 clean.
    return pd.DataFrame({
        "sequence": ["O1", "O2", "O3"],
        "S1": [100, 50, 20], "S2": [100, 3, 0], "S3": [100, 50, 20],
        "Bext1": [0, 5, 0], "Bpcr": [10, 0, 0],
    })


def test_invalid_method():
    with pytest.raises(ValueError):
        CleaningProcessor(method="bogus")


def test_subtract_removes_blank_count_by_batch(manifest, batches, abundance):
    df, rep, res = CleaningProcessor(method="subtract").clean(
        abundance, manifest, id_col="sequence", batches=batches
    )
    by = df.set_index("sequence")
    # O1: Bpcr (10) applies everywhere
    assert by.loc["O1", "S1"] == 90 and by.loc["O1", "S3"] == 90
    # O2: Bext1 (5) applies to EXP1 only; never below 0
    assert by.loc["O2", "S1"] == 45 and by.loc["O2", "S2"] == 0 and by.loc["O2", "S3"] == 50
    assert by.loc["O3", "S1"] == 20
    # blanks themselves are unchanged
    assert list(df["Bext1"]) == [0, 5, 0] and list(df["Bpcr"]) == [10, 0, 0]
    r = rep.set_index("eventID")
    assert r.loc["S1", "n_reads_removed"] == 15 and r.loc["S1", "n_otus_reduced"] == 2
    assert r.loc["S1", "n_otus_removed"] == 0
    assert r.loc["S2", "n_reads_removed"] == 13 and r.loc["S2", "n_otus_removed"] == 1
    assert r.loc["S3", "n_reads_removed"] == 10 and r.loc["S3", "driving_controls"] == "Bpcr"
    assert r.loc["S1", "batch"] == "EXP1"
    assert res.total_reads_removed == 38 and res.batched
    flagged = dict(zip(df["sequence"], df["in_negative_control"]))
    assert flagged["O1"] and flagged["O2"] and not flagged["O3"]


def test_min_reads_zeroes_small_counts_after_blanks(manifest):
    ab = pd.DataFrame({
        "sequence": ["O1", "O2", "O3", "O4"],
        "S1": [15, 9, 20, 10], "S2": [0, 0, 0, 0], "S3": [0, 0, 0, 0],
        "Bext1": [0, 0, 0, 0], "Bpcr": [10, 0, 0, 0],
    })
    df, rep, res = CleaningProcessor(method="subtract", min_reads=10).clean(
        ab, manifest, id_col="sequence", batches=None
    )
    # O1: 15 - 10 (blank) = 5 < 10 -> 0; O2: 9 < 10 untouched by blanks -> 0;
    # O3 stays; O4 = 10 is not below the threshold, so it stays.
    assert list(df["S1"]) == [0, 0, 20, 10]
    assert list(df["Bpcr"]) == [10, 0, 0, 0]  # blanks are never thresholded
    r = rep.set_index("eventID")
    assert r.loc["S1", "n_reads_removed"] == 24  # 10 by the blank + 5 + 9 below threshold
    assert r.loc["S1", "n_reads_below_min"] == 14
    assert r.loc["S1", "n_otus_removed"] == 2
    # ASVs with reads: 4 before, still 4 after the blank (O1 15 -> 5), 2 after min_reads.
    assert r.loc["S1", "n_otus_before"] == 4
    assert r.loc["S1", "n_otus_after_blanks"] == 4
    assert r.loc["S1", "n_otus_after"] == 2
    assert res.total_reads_removed == 24 and res.reads_removed_below_min == 14
    assert res.min_reads == 10


def test_negative_min_reads_rejected():
    with pytest.raises(ValueError):
        CleaningProcessor(min_reads=-1)


def test_subtract_uses_largest_blank(manifest, abundance):
    ab = abundance.copy()
    ab["Bpcr"] = [10, 40, 0]  # both blanks see O2 now: 40 (Bpcr) beats 5 (Bext1)
    batches = {"S1": "EXP1", "Bext1": "EXP1"}
    df, _, _ = CleaningProcessor(method="subtract").clean(ab, manifest, id_col="sequence",
                                                          batches=batches)
    assert df.set_index("sequence").loc["O2", "S1"] == 10


def test_remove_all_zeroes_otu_by_batch(manifest, batches, abundance):
    df, rep, res = CleaningProcessor(method="remove_all").clean(
        abundance, manifest, id_col="sequence", batches=batches
    )
    by = df.set_index("sequence")
    assert by.loc["O1", "S1"] == 0 and by.loc["O1", "S3"] == 0
    assert by.loc["O2", "S1"] == 0 and by.loc["O2", "S3"] == 50  # EXP1 blank, S3 is EXP2
    r = rep.set_index("eventID")
    assert r.loc["S1", "n_otus_removed"] == 2 and r.loc["S1", "n_reads_removed"] == 150
    assert r.loc["S3", "n_otus_removed"] == 1 and r.loc["S3", "n_reads_removed"] == 100


def test_no_batches_every_blank_cleans_every_sample(manifest, abundance):
    df, rep, res = CleaningProcessor(method="remove_all").clean(
        abundance, manifest, id_col="sequence", batches=None
    )
    assert df.set_index("sequence").loc["O2", "S3"] == 0
    assert not res.batched
    assert set(rep.set_index("eventID").loc["S3", "driving_controls"].split("|")) == {"Bext1", "Bpcr"}


def test_sample_without_batch_cleaned_by_every_blank(manifest, abundance, caplog):
    batches = {"S1": "EXP1", "S2": "EXP1", "S3": None, "Bext1": "EXP1"}
    with caplog.at_level(logging.WARNING):
        df, _, _ = CleaningProcessor(method="remove_all").clean(
            abundance, manifest, id_col="sequence", batches=batches
        )
    assert df.set_index("sequence").loc["O2", "S3"] == 0
    assert any("without one" in r.message and "S3" in r.message for r in caplog.records)


def test_read_batch_column(tmp_path, caplog):
    csv = tmp_path / "samples.csv"
    csv.write_text("\ufeffSamp_Name,Extraction_Batch_ID\nS1,E1\nS2,NA\nBext1,E1\n", encoding="utf-8")
    assert read_batch_column(csv, "extraction_batch_id") == {"S1": "E1", "S2": None, "Bext1": "E1"}
    assert read_batch_column(csv, "all") is None
    with caplog.at_level(logging.WARNING):
        assert read_batch_column(csv, "pcr_plate") is None
    assert any("'pcr_plate'" in r.message for r in caplog.records)


def test_orphan_control_classified_by_name_and_warned(manifest, abundance, caplog):
    """A control column absent from the manifest (e.g. Blank-PCR-3) is classified by name."""
    ab = abundance.copy()
    ab["Blank-PCR-3"] = [7, 0, 0]  # an orphan PCR blank, not in the manifest
    with caplog.at_level(logging.WARNING):
        df, rep, res = CleaningProcessor(method="remove_all").clean(ab, manifest, id_col="sequence")
    assert res.n_controls == 3  # Bext1, Bpcr, Blank-PCR-3
    assert any("Blank-PCR-3" in r.message and "absent" in r.message for r in caplog.records)


def test_zero_controls_warns(caplog):
    m = SampleManifest(rows=[_sample("S1", "EXP1"), _sample("S2", "EXP1")])
    ab = pd.DataFrame({"sequence": ["O1"], "S1": [10], "S2": [10]})
    with caplog.at_level(logging.WARNING):
        df, rep, res = CleaningProcessor(method="remove_all").clean(ab, m, id_col="sequence")
    assert res.n_controls == 0 and res.total_reads_removed == 0
    assert any("at least one negative control" in r.message for r in caplog.records)


def test_explicit_sample_cols_excludes_numeric_meta(manifest):
    """On a taxonomy table, explicit sample_cols must protect numeric NON-sample columns
    (e.g. pident) from being treated as samples (the D3 case)."""
    tax = pd.DataFrame({
        "ASV_ID": ["O1", "O2"],
        "pident": [100.0, 98.0],          # numeric but NOT a sample
        "genus": ["Bos", "Cervus"],
        "S1": [100, 50], "S3": [100, 50],
        "Bpcr": [10, 0],
    })
    sample_cols = ["S1", "S3", "Bpcr"]
    cleaned, rep, res = CleaningProcessor(method="remove_all").clean(
        tax, manifest, id_col="ASV_ID", sample_cols=sample_cols
    )
    # pident untouched (not treated as a sample); O1 removed from S1/S3 (in PCR blank)
    assert list(cleaned["pident"]) == [100.0, 98.0]
    by = cleaned.set_index("ASV_ID")
    assert by.loc["O1", "S1"] == 0 and by.loc["O2", "S1"] == 50
    assert set(rep["eventID"]) == {"S1", "S3"}  # Bpcr is a control, not a bio sample


def test_blank_batch_matching_no_sample_warns(caplog):
    m = SampleManifest(rows=[_sample("S1"), _neg("Bext9", "extraction negative")])
    ab = pd.DataFrame({"sequence": ["O1"], "S1": [10], "Bext9": [5]})
    with caplog.at_level(logging.WARNING):
        df, _, _ = CleaningProcessor(method="remove_all").clean(
            ab, m, id_col="sequence", batches={"S1": "EXP1", "Bext9": "EXP9"}
        )
    assert df.loc[0, "S1"] == 10
    assert any("matches no biological sample" in r.message for r in caplog.records)


def test_positive_control_not_used_for_decontamination(caplog):
    """A positive/mock control deliberately contains target species; it must NOT be used
    as a decontamination control (would erase real reads). It is excluded from controls,
    its OTUs are not flagged in_negative_control, and the skip is WARNed -- not silent."""
    m = SampleManifest(rows=[
        _sample("S1", "EXP1"), _sample("S2", "EXP1"),
        _pos("CPOS", "EXP1"),
    ])
    # O1 is the shared target species: present in both real samples and the positive control.
    ab = pd.DataFrame({
        "sequence": ["O1", "O2"],
        "S1": [100, 30], "S2": [200, 0],
        "CPOS": [150, 0],
    })
    with caplog.at_level(logging.WARNING):
        df, rep, res = CleaningProcessor(method="remove_all").clean(ab, m, id_col="sequence")
    # The positive control is not counted as a decontamination control.
    assert res.n_controls == 0 and res.total_reads_removed == 0
    # O1 is not flagged as in_negative_control (the positive control is not a negative one).
    flagged = dict(zip(df["sequence"], df["in_negative_control"]))
    assert not flagged["O1"] and not flagged["O2"]
    # Real reads of the shared target species survive untouched.
    by = df.set_index("sequence")
    assert by.loc["O1", "S1"] == 100 and by.loc["O1", "S2"] == 200
    # The skip is on the record (no-silent-fallbacks policy).
    assert any("CPOS" in r.message and "not used as a decontamination control" in r.message
               for r in caplog.records)


def test_orphan_positive_control_classified_by_name_not_used(caplog):
    """A positive/mock control column absent from the manifest (classified by name) must
    likewise be excluded from decontamination, with a [WARN]."""
    m = SampleManifest(rows=[_sample("S1", "EXP1"), _sample("S2", "EXP1")])
    ab = pd.DataFrame({
        "sequence": ["O1"],
        "S1": [100], "S2": [200],
        "Mock1": [150],  # orphan positive/mock control, classifies as positive control
    })
    with caplog.at_level(logging.WARNING):
        df, rep, res = CleaningProcessor(method="remove_all").clean(ab, m, id_col="sequence")
    assert res.n_controls == 0 and res.total_reads_removed == 0
    by = df.set_index("sequence")
    assert by.loc["O1", "S1"] == 100 and by.loc["O1", "S2"] == 200
    assert any("Mock1" in r.message and "not used as a decontamination control" in r.message
               for r in caplog.records)


def test_unclassified_control_like_surfaces_warn_reason(caplog):
    """An orphan column whose name looks like a control but matches no rule is treated as a
    biological sample, but the specific 'looks like a control -- verify' reason must be on
    the record, not just the generic 'absent from manifest' message."""
    m = SampleManifest(rows=[_sample("S1", "EXP1"), _neg("Bpcr", "PCR negative", None)])
    ab = pd.DataFrame({
        "sequence": ["O1"],
        "S1": [100], "Neg-thing": [40], "Bpcr": [0],
    })
    with caplog.at_level(logging.WARNING):
        CleaningProcessor(method="remove_all").clean(ab, m, id_col="sequence")
    assert any("Neg-thing" in r.message and "looks like a control" in r.message
               for r in caplog.records)

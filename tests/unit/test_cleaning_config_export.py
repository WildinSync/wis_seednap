"""Cleaning config (metadata block, mode/method/batch_by), control identity read from the
sample sheet's samp_category column, and the flag/remove long export."""

import logging

import pandas as pd
import pytest
from pydantic import ValidationError

from seednap.config.manifest_migrate import migrate_to_manifest
from seednap.config.models import PipelineConfig
from seednap.errors.preflight import preflight_checks
from seednap.steps.cleaning import CleaningProcessor, read_batch_column
from seednap.steps.formatting.long_formatter import combine_original_and_cleaned


def _base(tmp_path, steps=("trim", "swarm", "taxonomy", "report")) -> dict:
    return {
        "marker": {
            "name": "t",
            "primers": {"forward": "ACACCGCCCGTCACTCT", "reverse": "CTTCCGGTACACTTACCATG"},
        },
        "paths": {
            "raw_data": str(tmp_path),
            "output": str(tmp_path / "o"),
            "logs": str(tmp_path / "o" / "l"),
        },
        "taxonomy": {"method": "blast", "databases": {"blast": {"fasta": str(tmp_path / "ref.fasta")}}},
        "pipeline": {"steps": list(steps)},
    }


# --------------------------------------------------------------------------- config
def test_cleaning_defaults(tmp_path):
    cfg = PipelineConfig(**_base(tmp_path))
    assert (cfg.cleaning.mode, cfg.cleaning.method, cfg.cleaning.batch_by) == (
        "flag", "subtract", "extraction_batch_id")
    assert cfg.metadata.samples is None and cfg.metadata.demultiplexing is None


def test_clean_step_works_without_metadata_samples(tmp_path):
    d = _base(tmp_path, steps=("trim", "swarm", "taxonomy", "clean", "export"))
    cfg = PipelineConfig(**d)
    assert cfg.metadata.samples is None and cfg.cleaning.low_read_threshold == 10


def test_removed_project_metadata_is_ignored_with_warning(tmp_path, caplog):
    d = _base(tmp_path)
    d["report"] = {"project_metadata": str(tmp_path / "p.csv")}
    with caplog.at_level(logging.WARNING):
        cfg = PipelineConfig(**d)
    assert not hasattr(cfg.report, "project_metadata")
    assert any("project_metadata was removed" in r.message for r in caplog.records)


def test_old_cleaning_mode_subtract_explains_new_keys(tmp_path):
    d = _base(tmp_path)
    d["cleaning"] = {"mode": "subtract"}
    with pytest.raises(ValidationError, match="cleaning.method"):
        PipelineConfig(**d)


def test_old_metadata_keys_move_with_warning(tmp_path, caplog):
    d = _base(tmp_path)
    d["demultiplex"] = {"protocol": "ligation", "metadata": str(tmp_path / "lab.csv")}
    d["report"] = {"sample_metadata": str(tmp_path / "field.csv")}
    with caplog.at_level(logging.WARNING):
        cfg = PipelineConfig(**d)
    assert cfg.metadata.demultiplexing.name == "lab.csv"
    assert cfg.metadata.samples.name == "field.csv"
    assert any("moved to metadata.samples" in r.message for r in caplog.records)


def test_old_and_new_metadata_key_both_set_is_an_error(tmp_path):
    d = _base(tmp_path)
    d["report"] = {"sample_metadata": str(tmp_path / "a.csv")}
    d["metadata"] = {"samples": str(tmp_path / "b.csv")}
    with pytest.raises(ValidationError, match="keep only metadata.samples"):
        PipelineConfig(**d)


def test_preflight_flags_missing_sheet(tmp_path):
    (tmp_path / "ref.fasta").write_text(">a\nACGT\n")
    d = _base(tmp_path)
    d["metadata"] = {"samples": str(tmp_path / "nope.csv")}
    problems = preflight_checks(PipelineConfig(**d))
    assert any("metadata.samples" in str(p) for p in problems)


# --------------------------------------------------------------- control identity
def test_samp_category_column_beats_the_name(tmp_path, caplog):
    csv = tmp_path / "metadata_samples.csv"
    csv.write_text(
        "eventID,samp_category,neg_cont_type,extraction_batch_id\n"
        "S1,sample,,E1\n"
        "EB_1,Negative control,extraction_negative,E1\n"   # name is not a control pattern
        "X2,negative_control,,\n"                         # no type -> other: unspecified
        "Blank-ext-9,sample,,E1\n",                        # CSV says sample: trust it
        encoding="utf-8",
    )
    with caplog.at_level(logging.WARNING):
        m = migrate_to_manifest(csv, target_gene="t")
    rows = {r.eventID: r for r in m.rows}
    assert rows["EB_1"].samp_category == "negative control"
    assert rows["EB_1"].neg_cont_type == "extraction negative"
    assert rows["X2"].neg_cont_type == "other: unspecified"
    assert rows["Blank-ext-9"].samp_category == "sample"
    assert any("Blank-ext-9" in r.message and "kept as a sample" in r.message
               for r in caplog.records)


def test_unknown_samp_category_falls_back_to_name(tmp_path, caplog):
    csv = tmp_path / "metadata_samples.csv"
    csv.write_text("eventID,samp_category\nBlank-PCR-1,whatever\n", encoding="utf-8")
    with caplog.at_level(logging.WARNING):
        m = migrate_to_manifest(csv, target_gene="t")
    assert m.rows[0].samp_category == "negative control"
    assert any("'whatever'" in r.message for r in caplog.records)


# ------------------------------------------------------------------------ export
def _long(rows, flag=None):
    df = pd.DataFrame(rows, columns=["species", "sequence", "nb_reads", "eventID"])
    if flag is not None:
        df["in_negative_control"] = flag
    return df


def test_flag_export_keeps_original_and_cleaned_counts():
    original = _long([("a", "AC", 100, "S1"), ("a", "AC", 3, "S2"), ("b", "GT", 20, "S1")])
    # cleaning took 10 from AC/S1 and all of AC/S2 (so that row is gone from the cleaned table)
    cleaned = _long([("a", "AC", 90, "S1"), ("b", "GT", 20, "S1")], flag=[True, False])
    out = combine_original_and_cleaned(original, cleaned)
    assert list(out.columns) == ["species", "sequence", "original_read_count",
                                 "cleaned_read_count", "eventID", "in_negative_control"]
    got = {(r.sequence, r.eventID): (r.original_read_count, r.cleaned_read_count,
                                     r.in_negative_control) for r in out.itertuples()}
    assert got == {("AC", "S1"): (100, 90, True), ("AC", "S2"): (3, 0, True),
                   ("GT", "S1"): (20, 20, False)}


def test_flag_export_rejects_ambiguous_rows():
    original = _long([("a", "AC", 1, "S1"), ("a2", "AC", 2, "S1")])
    with pytest.raises(ValueError, match="repeated"):
        combine_original_and_cleaned(original, original)


# ------------------------------------------------------------- no sample sheet
def test_cleaning_without_sheet_detects_blanks_by_name(caplog):
    ab = pd.DataFrame({
        "ASV_ID": ["O1", "O2"], "pident": [99.0, 98.0], "count": [130, 60], "taxid": [7, 8],
        "best_identity:db": [0.99, 0.98], "species": ["a", "b"],
        "S1": [100, 50], "S2": [20, 10], "Blank-PCR-1": [10, 0], "CEXT1": [0, 5],
    })
    with caplog.at_level(logging.WARNING):
        df, rep, res = CleaningProcessor(method="subtract").clean(ab, None, id_col="ASV_ID")
    assert res.n_controls == 2 and res.n_samples == 2 and not res.batched
    # per-OTU numeric columns are not samples and stay untouched
    assert list(df["count"]) == [130, 60] and list(df["taxid"]) == [7, 8]
    by = df.set_index("ASV_ID")
    assert by.loc["O1", "S1"] == 90 and by.loc["O2", "S2"] == 5
    warns = [r.message for r in caplog.records if "metadata.samples" in r.message]
    assert len(warns) == 1 and "Blank-PCR-1" in warns[0] and "CEXT1" in warns[0]


# ------------------------------------------------------------ material_sample_id
def test_material_sample_id_is_the_sample_key(tmp_path):
    csv = tmp_path / "metadata_samples.csv"
    csv.write_text(
        "eventID,Material_Sample_ID,samp_category,extraction_batch_id\n"
        "EV1,S1,sample,E1\nEV2,BE1,negative control,E1\n",
        encoding="utf-8",
    )
    m = migrate_to_manifest(csv, target_gene="t")
    assert [r.eventID for r in m.rows] == ["S1", "BE1"]
    assert read_batch_column(csv, "extraction_batch_id") == {"S1": "E1", "BE1": "E1"}

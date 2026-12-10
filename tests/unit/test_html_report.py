"""HTMLReportBuilder correctness regressions.

Three confirmed bugs, each a behaviour that was wrong before the fix:

1. _section_taxonomy divided by len(tax) with no guard, so a taxonomy CSV with a
   header but zero feature rows (all-chimera / non-amplifying run) raised
   ZeroDivisionError and the whole report was lost. It must now render an
   explanatory empty-run note instead.
2. _richness's full-OTU-table fallback omitted the SWARM metadata columns
   cloud/amplicon/abundance from its exclusion set, so those per-OTU metadata
   columns were counted as phantom per-sample read-count columns. They must be
   excluded; only real sample columns survive.
3. Control detection was hardcoded to the literal 'blank' name prefix, silently
   counting legacy controls (CNEG/CEXT/water/etc.) as biological samples. It now
   uses config.manifest.classify_control.
"""

import pandas as pd
import pytest

from seednap.steps.report.html_report import HTMLReportBuilder, _is_negative_control


def _tracking_df(samples):
    """Minimal per-sample read-tracking frame for the report builder."""
    return pd.DataFrame(
        {
            "sample": samples,
            "raw": [100] * len(samples),
            "nonchim": [80] * len(samples),
            "pct_retained": [80.0] * len(samples),
        }
    )


def _builder(df, **kwargs):
    return HTMLReportBuilder(marker="teleo", tracking_df=df, **kwargs)


def test_section_taxonomy_zero_rows_does_not_divide_by_zero(tmp_path):
    """A header-only taxonomy CSV (0 feature rows) must render a note, not crash."""
    tax = tmp_path / "tax.csv"
    # Header present, zero data rows -> pd.read_csv returns a 0-row frame.
    pd.DataFrame(columns=["ASV_ID", "species", "genus", "sampleA"]).to_csv(tax, index=False)
    b = _builder(_tracking_df(["sampleA"]), taxonomy_csv=tax)
    html = b._section_taxonomy({})
    assert html is not None
    assert "No features survived" in html
    # And the full render must not raise.
    assert "<html" in b.render().lower()


def test_richness_excludes_swarm_metadata_columns(tmp_path):
    """cloud/amplicon/abundance are per-OTU metadata, never phantom samples."""
    otu = tmp_path / "otu_table_full.csv"
    pd.DataFrame(
        {
            "OTU": ["OTU_1", "OTU_2"],
            "total": [30, 10],
            "cloud": [5, 2],
            "amplicon": ["seedA", "seedB"],
            "length": [120, 121],
            "abundance": [25, 8],
            "chimera": ["N", "N"],
            "spread": [2, 1],
            "sequence": ["ACGT", "TTGC"],
            "sampleA": [20, 5],
            "sampleB": [10, 5],
        }
    ).to_csv(otu, index=False)
    # No taxonomy CSV, so _richness falls back to the full OTU table.
    b = _builder(_tracking_df(["sampleA", "sampleB"]), otu_table_full=otu)
    rich = b._richness()
    assert rich is not None
    # Only the two real sample columns appear; the metadata columns must not.
    assert set(rich.index) == {"sampleA", "sampleB"}
    for phantom in ("cloud", "amplicon", "abundance", "total", "spread"):
        assert phantom not in rich.index


def test_negative_control_detection_recognises_legacy_names():
    """Legacy control conventions are detected, not just the 'blank' prefix."""
    for ctrl in ("Blank-ext-1", "CNEG01", "CEXT_3", "EXT_NC", "PCR_NC", "water control"):
        assert _is_negative_control(ctrl) is True
    # Positive controls and real samples are not negative controls.
    assert _is_negative_control("CPOS_1") is False
    assert _is_negative_control("Site_A_rep1") is False


def test_n_controls_counts_legacy_controls():
    """_n_controls must count legacy-named controls a 'blank' prefix would miss."""
    df = _tracking_df(["Site_A", "Site_B", "CNEG01", "EXT_NC"])
    b = _builder(df)
    assert b._n_controls() == 2


def test_n_controls_warns_when_zero_controls(capsys, caplog):
    """A non-empty dataset with no detectable controls must emit a [WARN]."""
    df = _tracking_df(["Site_A", "Site_B"])
    b = _builder(df)
    import logging

    with caplog.at_level(logging.WARNING):
        assert b._n_controls() == 0
    assert any("0" in r.getMessage() and "control" in r.getMessage().lower()
               for r in caplog.records)


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-v"]))


def test_contamination_table_shows_feature_sequence(tmp_path):
    """Control-positive features are listed with their ID and sequence."""
    tax = tmp_path / "tax.csv"
    pd.DataFrame({
        "ASV_ID": ["ASV_1", "ASV_2"], "species": ["Homo_sapiens", "Thunnus_albacares"],
        "Sequence": ["ACGTACGTAAACCC", "TTTTGGGGCCCC"],
        "CNEG01_01": [12, 0], "S1": [3, 50],
    }).to_csv(tax, index=False)
    html = _builder(_tracking_df(["S1", "CNEG01_01"]), taxonomy_csv=tax)._section_contamination()
    assert '<code class="seq">ACGTACGTAAACCC</code>' in html
    assert "ASV_1" in html and "TTTTGGGGCCCC" not in html  # ASV_2 has no control reads


def test_ligation_report_labels_tag_assigned_not_raw(tmp_path):
    """After ligation demux the first step is tag_assigned, with library totals."""
    df = pd.DataFrame({
        "sample": ["S1"], "tag_assigned": [100], "tags_agreed": [90], "primer_found": [60],
        "nonchim": [55], "pct_retained": [55.0], "orient_fwd": [31], "orient_rev": [29],
        "pct_R1_fwd_primer": [100.0],
    })
    dm = pd.DataFrame([{"library": "L1", "read_pairs": 1000, "assigned": 100,
                        "pct_assigned": 10.0, "tags_disagree": 10, "primer_found": 60,
                        "pct_primer_found": 60.0}])
    b = HTMLReportBuilder(marker="teleo", tracking_df=df, demux_summary_df=dm,
                          steps=["tag_assigned", "tags_agreed", "primer_found", "nonchim"])
    abstract = b._abstract()
    assert "1,000 read pairs in 1 ligation library" in abstract
    assert "raw read pairs" not in abstract
    section = b._section_read_tracking({})
    assert "tags disagree (discarded)" in section
    assert "% R1 fwd after realign" in section and "100.0%" in section
    assert "<html" in b.render().lower()


def test_per_sample_section_shows_asvs_per_step_not_reads(tmp_path):
    """Per-sample detail: ASVs from merging through cleaning; no read or % columns.
    A blank is not cleaned (NA in the cleaning columns); a sample with 0 ASVs stays 0."""
    df = _tracking_df(["S1", "S2", "blank-ext-1"])
    fc = pd.DataFrame({"sample": ["S1", "S2", "blank-ext-1"],
                       "merged": [30, 0, 4], "nonchim": [25, 0, 3]})
    clean = tmp_path / "cleaning_report.csv"
    pd.DataFrame({"eventID": ["S1"], "n_otus_after_blanks": [22], "n_otus_after": [18]}).to_csv(
        clean, index=False)
    state = {"steps": {"clean": {"metadata": {"cleaning": {"min_reads": 10}}}}}
    b = _builder(df, feature_counts_df=fc, cleaning_report_csv=clean, state=state)
    table, cols = b._per_sample_features()
    assert cols == ["merged", "nonchim", "after blanks", "after min_reads (10)"]
    assert list(table.loc["S1"]) == [30, 25, 22, 18]
    assert list(table.loc["S2"]) == [0, 0, 0, 0]
    assert table.loc["blank-ext-1", "nonchim"] == 3
    assert pd.isna(table.loc["blank-ext-1", "after blanks"])
    html = b._section_per_sample({})
    assert "% retained" not in html and "nonchim reads" not in html
    assert "after min_reads (10)" in html


def test_per_sample_section_without_cleaning_stops_at_feature_table():
    """No cleaning report: the table has only the feature stages and says so."""
    df = _tracking_df(["S1"])
    fc = pd.DataFrame({"sample": ["S1"], "merged": [5], "nonchim": [4]})
    b = _builder(df, feature_counts_df=fc)
    _, cols = b._per_sample_features()
    assert cols == ["merged", "nonchim"]
    assert "not cleaned" in b._section_per_sample({})

"""Ligation demultiplex -> trim -> read tracking on a synthetic library, with real cutadapt.

Checks that the per-sample outputs are gzipped and correctly oriented, that no
intermediate file survives, that the cutadapt reports are kept, and that read
tracking follows each sample from its demultiplexed reads through primer
detection to trimming.
"""

import gzip
import shutil

import pytest

from seednap.steps.report import ReadTrackingBuilder
from seednap.steps.trimming import LigationTrimmer, StandardTrimmer
from seednap.utils.sequences import reverse_complement

pytestmark = pytest.mark.skipif(shutil.which("cutadapt") is None, reason="cutadapt not on PATH")

FWD = "ACACCGCCCGTCACTCT"
REV = "CTTCCGGTACACTTACCATG"
INSERT = "GATTAGATACCCCACTATGCTTAGCCCTAAACATAGATAATTTTACAACAAAATAATTCGCCAGAG"
TAGS = {"S1": "ACACACAC", "S2": "AGCTAGCT"}
UNKNOWN_TAG = "TTTTGGGG"
# (sample tag, pairs in the expected orientation, pairs in the reverse orientation)
LIBRARY = [("S1", 3, 2), ("S2", 4, 0)]
N_UNKNOWN = 5
# Pairs with S1's tag on one end and S2's on the other (discarded by tags agreement),
# and S2 pairs carrying only the R1 tag (kept, assigned by R1).
N_DISAGREE = 3
N_R1_ONLY = 2


def _pair(tag, reverse_orientation, far_tag=None):
    """A read pair of one amplicon; ``far_tag`` is the tag ligated at the other end."""
    far_tag = tag if far_tag is None else far_tag
    fragment = tag + FWD + INSERT + reverse_complement(REV) + reverse_complement(far_tag)
    r1, r2 = fragment, reverse_complement(fragment)
    return (r2, r1) if reverse_orientation else (r1, r2)


def _pair_r1_tag_only(tag):
    """A pair whose only tag is at the R1 start (no R2 tag, no read-through tag)."""
    r1 = tag + FWD + INSERT + reverse_complement(REV)
    return r1, reverse_complement(FWD + INSERT + reverse_complement(REV))


def _write_fastq_gz(path, seqs):
    with gzip.open(path, "wt") as fh:
        for i, seq in enumerate(seqs):
            fh.write(f"@read{i}\n{seq}\n+\n{'I' * len(seq)}\n")


def _read_seqs(path):
    with gzip.open(path, "rt") as fh:
        return fh.read().splitlines()[1::4]


@pytest.fixture
def library(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    pairs = []
    for sample, n_fwd, n_rev in LIBRARY:
        pairs += [_pair(TAGS[sample], False)] * n_fwd + [_pair(TAGS[sample], True)] * n_rev
    pairs += [_pair(UNKNOWN_TAG, False)] * N_UNKNOWN
    pairs += [_pair(TAGS["S1"], False, far_tag=TAGS["S2"])] * N_DISAGREE
    pairs += [_pair_r1_tag_only(TAGS["S2"])] * N_R1_ONLY
    _write_fastq_gz(raw / "LIB1_S1_L001_R1.fastq.gz", [p[0] for p in pairs])
    _write_fastq_gz(raw / "LIB1_S1_L001_R2.fastq.gz", [p[1] for p in pairs])
    meta = tmp_path / "meta.csv"
    meta.write_text(
        "eventID,tag_demultiplex,library\n"
        + "".join(f"{s},{t},LIB1\n" for s, t in TAGS.items())
        + "X1,GGGGCCCC,OTHER_LIB\n"
    )
    return raw, meta


def test_demux_trim_and_read_tracking(tmp_path, library):
    raw, meta = library
    demux = tmp_path / "demux"
    trimmer = LigationTrimmer()
    tag_files = trimmer.generate_tag_files(meta, demux / "cutadapt_tags", libraries=["LIB1"])
    assert list(tag_files) == ["LIB1"]

    written = trimmer.process_library(
        raw_reads_dir=raw,
        library_name="LIB1",
        tag_file=trimmer.library_tag_file(tag_files, "LIB1", meta),
        output_dir=demux / "samples",
        work_dir=demux / "work" / "LIB1",
        log_dir=demux / "logs",
        forward_primer=FWD,
        reverse_primer=REV,
    )

    assert sorted(written) == ["S1", "S2"]
    assert not (demux / "work" / "LIB1").exists()
    assert sorted(p.name for p in (demux / "samples").iterdir()) == [
        "S1.R1.fastq.gz", "S1.R2.fastq.gz", "S2.R1.fastq.gz", "S2.R2.fastq.gz",
    ]
    # Both orientations end up forward-strand in R1, reverse-strand in R2.
    s1_r1 = _read_seqs(demux / "samples" / "S1.R1.fastq.gz")
    s1_r2 = _read_seqs(demux / "samples" / "S1.R2.fastq.gz")
    assert len(s1_r1) == len(s1_r2) == 5
    assert all(seq.startswith(FWD) for seq in s1_r1)
    assert all(seq.startswith(REV) for seq in s1_r2)
    # The tag-annotated headers written for the agreement check are restored.
    with gzip.open(demux / "samples" / "S1.R1.fastq.gz", "rt") as fh:
        assert all("r1tag=" not in h for h in fh.read().splitlines()[0::4])
    assert len(_read_seqs(demux / "samples" / "S2.R1.fastq.gz")) == 4 + N_R1_ONLY
    assert sorted(p.name for p in (demux / "logs").iterdir()) == [
        "LIB1_demultiplex.txt",
        "S1_demux_counts.tsv", "S1_primer_round1.txt", "S1_primer_round2.txt",
        "S2_demux_counts.tsv", "S2_primer_round1.txt", "S2_primer_round2.txt",
    ]
    counts = {
        s: dict(zip(*[ln.split("\t") for ln in
                      (demux / "logs" / f"{s}_demux_counts.tsv").read_text().splitlines()]))
        for s in ("S1", "S2")
    }
    disagree = sum(int(counts[s]["disagree"]) for s in counts)
    assert disagree == N_DISAGREE
    assert counts["S2"]["r1_only"] == str(N_R1_ONLY)
    assert counts["S1"]["orient_fwd"] == "3" and counts["S1"]["orient_rev"] == "2"

    trim_dir = tmp_path / "trim"
    for sample in written:
        r1, r2 = StandardTrimmer().trim_sample(
            demux / "samples" / f"{sample}.R1.fastq.gz",
            demux / "samples" / f"{sample}.R2.fastq.gz",
            trim_dir, sample, FWD, REV,
        )
        assert r1.name.endswith(".fastq.gz") and r2.name.endswith(".fastq.gz")
        assert all(seq == INSERT for seq in _read_seqs(r1))
    assert not list(trim_dir.glob("*TEMPORARY*"))

    builder = ReadTrackingBuilder(
        marker="teleo", logs_dir=trim_dir / "logs", demux_logs_dir=demux / "logs"
    )
    assert builder.steps == ["tag_assigned", "tags_agreed", "primer_found", "trimmed"]
    df = builder.build().set_index("sample")
    steps = ["tag_assigned", "tags_agreed", "primer_found", "trimmed"]
    s1_assigned = int(counts["S1"]["tag_assigned"])
    s2_assigned = int(counts["S2"]["tag_assigned"])
    assert s1_assigned + s2_assigned == 9 + N_DISAGREE + N_R1_ONLY
    assert df.loc["S1", steps].tolist() == [s1_assigned, 5, 5, 5]
    assert df.loc["S2", steps].tolist() == [s2_assigned, 6, 6, 6]
    assert df.loc["S1", ["orient_fwd", "orient_rev"]].tolist() == [3, 2]
    assert df.loc["S1", "pct_R1_fwd_primer"] == 100.0
    assert df.loc["S2", "pct_retained"] == round(6 / s2_assigned * 100, 2)

    summary = builder.demux_summary()
    assert summary.to_dict("records") == [
        {"library": "LIB1", "read_pairs": 14 + N_DISAGREE + N_R1_ONLY,
         "assigned": 9 + N_DISAGREE + N_R1_ONLY,
         "pct_assigned": round(100 * 14 / 19, 2), "tags_disagree": N_DISAGREE,
         "primer_found": 11, "pct_primer_found": round(100 * 11 / 14, 2)}
    ]
    assert builder.write_demux_summary(tmp_path / "report").name == "demux_summary.csv"


def test_read_tracking_without_demux_is_unchanged(tmp_path):
    builder = ReadTrackingBuilder(
        marker="teleo", logs_dir=tmp_path, demux_logs_dir=tmp_path / "missing"
    )
    assert builder.steps == ["raw", "trimmed"]
    assert builder.demux_summary().empty
    assert builder.write_demux_summary(tmp_path) is None


def test_tags_agreement_disabled_is_legacy(tmp_path, library):
    """With tags_agreement=False, pairs are assigned by the R1 tag only (legacy)."""
    raw, meta = library
    demux = tmp_path / "demux"
    trimmer = LigationTrimmer(tags_agreement=False)
    tag_files = trimmer.generate_tag_files(meta, demux / "cutadapt_tags", libraries=["LIB1"])
    trimmer.process_library(
        raw_reads_dir=raw, library_name="LIB1",
        tag_file=trimmer.library_tag_file(tag_files, "LIB1", meta),
        output_dir=demux / "samples", work_dir=demux / "work" / "LIB1",
        log_dir=demux / "logs", forward_primer=FWD, reverse_primer=REV,
    )
    builder = ReadTrackingBuilder(
        marker="teleo", logs_dir=tmp_path / "none", demux_logs_dir=demux / "logs"
    )
    assert builder.steps == ["tag_assigned", "primer_found", "trimmed"]
    row = (demux / "logs" / "S1_demux_counts.tsv").read_text().splitlines()
    rec = dict(zip(row[0].split("\t"), row[1].split("\t")))
    assert rec["tags_checked"] == "False" and rec["disagree"] == ""
    assert builder.demux_summary()["tags_disagree"].isna().all()


def test_tags_agreement_when_r2_has_no_tag(tmp_path):
    """Real cutadapt: pairs whose R2 carries no tag at all.

    The pair is kept on its R1 tag when no other tag is found, and discarded as soon
    as another sample's tag is found, here at the read-through end of R1 (which
    cutadapt's linked adapter for S1 does not trim, unlike S1's own read-through).
    """
    amplicon = FWD + INSERT + reverse_complement(REV)
    r2_untagged = reverse_complement(amplicon)
    s1, s2 = TAGS["S1"], TAGS["S2"]
    pairs = (
        [(s1 + amplicon, r2_untagged)] * 4                                   # r1_only
        # Same-sample read-through: cutadapt's linked S1 adapter trims it, so no
        # other tag is left on the pair -> r1_only, kept.
        + [(s1 + amplicon + reverse_complement(s1), r2_untagged)] * 2
        + [(s1 + amplicon + reverse_complement(s2), r2_untagged)] * 3        # disagree
    )
    raw = tmp_path / "raw"
    raw.mkdir()
    _write_fastq_gz(raw / "LIB1_S1_L001_R1.fastq.gz", [p[0] for p in pairs])
    _write_fastq_gz(raw / "LIB1_S1_L001_R2.fastq.gz", [p[1] for p in pairs])
    meta = tmp_path / "meta.csv"
    meta.write_text(
        "eventID,tag_demultiplex,library\n" + "".join(f"{s},{t},LIB1\n" for s, t in TAGS.items())
    )

    demux = tmp_path / "demux"
    trimmer = LigationTrimmer()
    tag_files = trimmer.generate_tag_files(meta, demux / "cutadapt_tags", libraries=["LIB1"])
    trimmer.process_library(
        raw_reads_dir=raw, library_name="LIB1",
        tag_file=trimmer.library_tag_file(tag_files, "LIB1", meta),
        output_dir=demux / "samples", work_dir=demux / "work" / "LIB1",
        log_dir=demux / "logs", forward_primer=FWD, reverse_primer=REV,
    )

    row = (demux / "logs" / "S1_demux_counts.tsv").read_text().splitlines()
    rec = dict(zip(row[0].split("\t"), row[1].split("\t")))
    assert (rec["tag_assigned"], rec["r1_only"], rec["agree"], rec["disagree"]) == (
        "9", "6", "0", "3"
    )
    assert rec["tags_agreed"] == "6"
    assert len(_read_seqs(demux / "samples" / "S1.R1.fastq.gz")) == 6

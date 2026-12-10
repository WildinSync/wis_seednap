"""Tags agreement check: classification of ligation read pairs by the tags on both ends."""

import gzip

from seednap.steps.trimming.tag_generator import TagFileGenerator
from seednap.steps.trimming.tags_agreement import (
    TagsAgreementChecker,
    check_tags_agreement,
    parse_tag_annotation,
)
from seednap.utils.sequences import reverse_complement as rc

FWD = "ACACCGCCCGTCACTCT"
REV = "CTTCCGGTACACTTACCATG"
INSERT = "GATTAGATACCCCACTATGCTTAGCCCTAAACATAGATAATTTTACAACAAAATAATTCGCC"
TAGS = {"A": "ACACACAC", "B": "AGCTAGCT", "C": "GGATCCAA"}


def _checker():
    return TagsAgreementChecker(TAGS, FWD, REV)


def _r1(tail_tag=None, head_tag=None):
    """R1 after tag demux: the R1 tag is trimmed; optional leftover tags at either end."""
    seq = FWD + INSERT + rc(REV)
    if tail_tag:
        seq += rc(TAGS[tail_tag]) + "AC"
    if head_tag:
        seq = "TT" + TAGS[head_tag] + seq
    return seq


def _r2(tail_tag=None, head_tag=None):
    """R2 after tag demux; optional leftover tags at either end."""
    seq = REV + rc(INSERT) + rc(FWD)
    if tail_tag:
        seq += rc(TAGS[tail_tag])
    if head_tag:
        seq = "TT" + TAGS[head_tag] + seq
    return seq


def test_no_other_tag_is_r1_only():
    assert _checker().classify("A", None, _r1(), _r2()) == "r1_only"


def test_same_tag_on_r2_agrees():
    assert _checker().classify("A", "A", _r1(), _r2()) == "agree"


def test_different_r2_tag_disagrees():
    assert _checker().classify("A", "B", _r1(), _r2()) == "disagree"


def test_read_through_tag_of_other_sample_disagrees():
    # R1 reads through into the far end of the molecule, which carries B's tag.
    assert _checker().classify("A", None, _r1(tail_tag="B"), _r2()) == "disagree"
    assert _checker().classify("A", None, _r1(), _r2(tail_tag="C")) == "disagree"


def test_read_through_tag_followed_by_long_adapter_is_found():
    # Short amplicon, long read: after the far tag the read runs on into adapter
    # sequence. The far tag must be found however long that adapter tail is.
    adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCTCGTATGCCGTCTTCTGCTTG"
    for n in (0, 20, 40, len(adapter)):
        r1 = FWD + INSERT + rc(REV) + rc(TAGS["B"]) + adapter[:n]
        r2 = REV + rc(INSERT) + rc(FWD) + rc(TAGS["C"]) + adapter[:n]
        assert _checker().classify("A", None, r1, _r2()) == "disagree", n
        assert _checker().classify("A", None, _r1(), r2) == "disagree", n
        assert _checker().classify("A", None, FWD + INSERT + rc(REV) + rc(TAGS["A"])
                                   + adapter[:n], _r2()) == "agree", n


def test_read_through_tag_of_same_sample_agrees():
    assert _checker().classify("A", None, _r1(tail_tag="A"), _r2()) == "agree"


def test_untrimmed_5p_tag_of_other_sample_disagrees():
    # cutadapt picked the far-end tag (B) for R1, leaving A's tag before the primer.
    assert _checker().classify("B", None, _r1(head_tag="A"), _r2()) == "disagree"


def test_tag_not_next_to_a_primer_is_ignored():
    # B's tag inside the amplicon, not adjacent to a primer: not a tag of the pair.
    r1 = FWD + INSERT[:20] + TAGS["B"] + INSERT[20:] + rc(REV)
    assert _checker().classify("A", None, r1, _r2()) == "r1_only"


def test_iupac_primer_anchor():
    checker = TagsAgreementChecker(TAGS, "ACACCGCCCGTCRCTCT", REV)
    assert checker.classify("A", None, _r1(), _r2(tail_tag="B")) == "disagree"


def test_parse_tag_annotation():
    assert parse_tag_annotation("read1 1:N:0 r1tag=A r2tag=no_adapter") == ("read1 1:N:0", "A", None)
    assert parse_tag_annotation("read1") == ("read1", None, None)


def test_check_tags_agreement_writes_kept_pairs(tmp_path):
    pairs = [
        ("p1 r1tag=A r2tag=A", _r1(), _r2()),               # agree
        ("p2 r1tag=A r2tag=no_adapter", _r1(), _r2()),      # r1 only
        ("p3 r1tag=A r2tag=B", _r1(), _r2()),               # disagree
        ("p4 r1tag=A r2tag=no_adapter", _r1(tail_tag="C"), _r2()),  # disagree
    ]
    r1_in, r2_in = tmp_path / "in.R1.fastq.gz", tmp_path / "in.R2.fastq.gz"
    for path, idx in ((r1_in, 1), (r2_in, 2)):
        with gzip.open(path, "wt") as fh:
            for name, s1, s2 in pairs:
                seq = s1 if idx == 1 else s2
                fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")
    out1, out2 = tmp_path / "out.R1.fastq.gz", tmp_path / "out.R2.fastq.gz"
    counts = check_tags_agreement(r1_in, r2_in, out1, out2, "A", _checker())
    assert counts.as_dict() == {"pairs_in": 4, "agree": 1, "r1_only": 1, "disagree": 2, "kept": 2}
    with gzip.open(out1, "rt") as fh:
        assert fh.read().splitlines()[0::4] == ["@p1", "@p2"]


# --- R2 tag not found by cutadapt: the pair is kept on R1 unless another tag is seen ---


def test_r2_tag_missing_and_nothing_else_found_keeps_r1():
    """No R2 tag, no leftover or read-through tag on either read: assigned by R1."""
    for sample in TAGS:
        assert _checker().classify(sample, None, _r1(), _r2()) == "r1_only"


def test_r2_tag_missing_but_other_sample_tag_on_r2_start_disagrees():
    # cutadapt reported no R2 tag, but B's tag sits right before the primer on R2.
    assert _checker().classify("A", None, _r1(), _r2(head_tag="B")) == "disagree"


def test_r2_tag_missing_but_same_sample_tag_on_r2_start_agrees():
    assert _checker().classify("A", None, _r1(), _r2(head_tag="A")) == "agree"


def test_r2_tag_missing_but_other_sample_tag_on_r1_start_disagrees():
    # A leftover tag of another sample at the R1 start, even without any R2 tag.
    assert _checker().classify("A", None, _r1(head_tag="C"), _r2()) == "disagree"


def test_r2_read_shorter_than_far_tag_keeps_r1():
    # R2 ends inside the far tag: the partial tag is not called, pair kept on R1.
    r2 = _r2() + rc(TAGS["B"])[:4]
    assert _checker().classify("A", None, _r1(), r2) == "r1_only"


def test_tag_not_in_library_is_not_another_sample():
    # An 8-mer before the primer that is not one of the library's tags names no
    # sample, so it cannot disagree: the pair is still kept on R1.
    r1 = "TT" + "TTTTGGGG" + _r1()
    assert _checker().classify("A", None, r1, _r2()) == "r1_only"


# --- several tags found: one disagreeing tag is enough to discard the pair ---


def test_r2_tag_agrees_but_read_through_disagrees():
    assert _checker().classify("A", "A", _r1(tail_tag="B"), _r2()) == "disagree"
    assert _checker().classify("A", "A", _r1(), _r2(tail_tag="B")) == "disagree"


def test_r2_tag_disagrees_even_if_read_through_agrees():
    assert _checker().classify("A", "B", _r1(tail_tag="A"), _r2(tail_tag="A")) == "disagree"


def test_all_tags_found_agree():
    assert _checker().classify(
        "A", "A", _r1(tail_tag="A"), _r2(tail_tag="A", head_tag="A")
    ) == "agree"


def test_duplicate_tag_in_library_is_rejected():
    import pytest

    with pytest.raises(ValueError, match="two samples"):
        TagsAgreementChecker({"A": "ACACACAC", "B": "acacacac"}, FWD, REV)


def test_check_tags_agreement_missing_r2_tag_keeps_pair_unchanged(tmp_path):
    """Pairs with no R2 tag are written as-is (sequences kept, headers cleaned on both mates);
    pairs whose R2 read carries another sample's tag are dropped."""
    pairs = [
        ("k1 r1tag=A r2tag=no_adapter", _r1(), _r2()),                  # kept, R1 only
        ("k2 r1tag=A r2tag=no_adapter", _r1(), _r2(tail_tag="A")),      # kept, agree
        ("d1 r1tag=A r2tag=no_adapter", _r1(), _r2(head_tag="B")),      # dropped
        ("d2 r1tag=A r2tag=no_adapter", _r1(tail_tag="C"), _r2()),      # dropped
    ]
    r1_in, r2_in = tmp_path / "in.R1.fastq.gz", tmp_path / "in.R2.fastq.gz"
    for path, idx in ((r1_in, 1), (r2_in, 2)):
        with gzip.open(path, "wt") as fh:
            for name, s1, s2 in pairs:
                seq = s1 if idx == 1 else s2
                fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")
    out1, out2 = tmp_path / "out.R1.fastq.gz", tmp_path / "out.R2.fastq.gz"
    counts = check_tags_agreement(r1_in, r2_in, out1, out2, "A", _checker())
    assert counts.as_dict() == {"pairs_in": 4, "agree": 1, "r1_only": 1, "disagree": 2, "kept": 2}
    for path, expected in ((out1, [_r1(), _r1()]), (out2, [_r2(), _r2(tail_tag="A")])):
        with gzip.open(path, "rt") as fh:
            lines = fh.read().splitlines()
        assert lines[0::4] == ["@k1", "@k2"]
        assert lines[1::4] == expected


def test_read_tag_fasta(tmp_path):
    gen = TagFileGenerator()
    meta = tmp_path / "meta.csv"
    meta.write_text("eventID,tag_demultiplex,library\nS1,acacacac,L1\nS2,AGCTAGCT,L1\n")
    files = gen.generate_ligation_tag_files(meta, tmp_path / "tags")
    assert TagFileGenerator.read_tag_fasta(files["L1"]) == {"S1": "ACACACAC", "S2": "AGCTAGCT"}

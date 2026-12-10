"""Tags agreement check for ligation-demultiplexed read pairs.

In a ligation library, each amplicon has a sample tag ligated at both ends. One end
is read at the 5' end of R1. The other end is read at the 5' end of R2, and also at
the 3' end of R1 when R1 reads through the whole amplicon (and symmetrically for
R2). Tag demultiplexing assigns a pair to a sample from R1. This module checks that
every *other* tag found on the pair names the same sample:

- no other tag found: the pair is kept, assigned by R1 only (``r1_only``);
- every other tag found is the R1 sample: the pair is kept (``agree``);
- any other tag found names a different sample: the pair is discarded
  (``disagree``).

The tags checked on each pair are:

1. the R2 tag reported by cutadapt during tag demultiplexing (written into the
   read header by ``--rename``, see :data:`RENAME_TEMPLATE`);
2. a tag left directly before a primer near the 5' start of R1 or R2 (a tag that
   cutadapt did not trim, e.g. because it picked the other end's tag);
3. a tag reverse complement directly after the last primer reverse complement in
   R1 or R2 (read-through into the far end of the molecule; the read may continue
   into adapter sequence after the tag).

Anchoring checks 2 and 3 on the primer keeps random 8-mers inside the amplicon from
being mistaken for tags. A read that ends inside the far tag simply has no tag
found at that end.
"""


import re
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Optional, Pattern, Set, Tuple, Union

import dnaio

from seednap.utils.sequences import reverse_complement

# Written by cutadapt into both mates' headers during tag demultiplexing; parsed and
# stripped again by check_tags_agreement. {r2.adapter_name} is "no_adapter" when R2
# carries no tag.
RENAME_TEMPLATE = "{header} r1tag={r1.adapter_name} r2tag={r2.adapter_name}"
_RE_TAG_ANNOTATION = re.compile(r" r1tag=(\S+) r2tag=(\S+)$")
_NO_ADAPTER = "no_adapter"

# Number of primer bases used to locate a primer (5' start) or its reverse
# complement (3' end) next to a tag.
PRIMER_ANCHOR_LEN = 12
# A leftover tag is looked for before a primer starting within this many bases of
# the read start (tag + a few spacer/noise bases).
MAX_5P_OFFSET = 30

_IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "[AG]", "Y": "[CT]", "S": "[CG]", "W": "[AT]", "K": "[GT]", "M": "[AC]",
    "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]", "N": "[ACGT]", "I": "[ACGT]",
}


def _iupac_regex(seq: str) -> Pattern[str]:
    """Compile an IUPAC primer fragment into a regex matching concrete bases.

    Args:
        seq: Primer fragment (IUPAC codes allowed).

    Returns:
        Compiled regular expression.
    """
    return re.compile("".join(_IUPAC.get(b, b) for b in seq.upper()))


@dataclass
class TagsAgreementCounts:
    """Pair counts of one sample's tags agreement check.

    Attributes:
        pairs_in: Pairs assigned to the sample by tag demultiplexing.
        agree: Kept pairs whose other tag(s) name the same sample.
        r1_only: Kept pairs where no other tag was found (assigned by R1).
        disagree: Discarded pairs where another tag names a different sample.
    """

    pairs_in: int = 0
    agree: int = 0
    r1_only: int = 0
    disagree: int = 0

    @property
    def kept(self) -> int:
        """Pairs written to the output (``agree + r1_only``)."""
        return self.agree + self.r1_only

    def __iadd__(self, other: "TagsAgreementCounts") -> "TagsAgreementCounts":
        """Add another sample's counts (library totals)."""
        self.pairs_in += other.pairs_in
        self.agree += other.agree
        self.r1_only += other.r1_only
        self.disagree += other.disagree
        return self

    def as_dict(self) -> Dict[str, int]:
        """Return the counts, plus ``kept``, as a plain dict."""
        d = asdict(self)
        d["kept"] = self.kept
        return d


class TagsAgreementChecker:
    """Find the tags on both ends of a read pair and compare them to the R1 sample.

    One checker is built per library (its tag set) and reused for every sample.
    """

    def __init__(
        self, sample_tags: Dict[str, str], forward_primer: str, reverse_primer: str
    ) -> None:
        """Index the library's tags and the primer anchors.

        Args:
            sample_tags: Mapping of sample name to its tag (5'->3' as ligated).
            forward_primer: Forward primer (5'->3', IUPAC).
            reverse_primer: Reverse primer (5'->3', IUPAC).

        Raises:
            ValueError: If two samples of the library share the same tag.
        """
        self.tag_to_sample: Dict[str, str] = {}
        self.tagrc_to_sample: Dict[str, str] = {}
        for sample, tag in sample_tags.items():
            tag = tag.upper()
            other = self.tag_to_sample.get(tag)
            if other is not None and other != sample:
                raise ValueError(
                    f"Tag {tag} is listed for two samples of the same library "
                    f"('{other}' and '{sample}'); a tag must identify one sample per "
                    f"library. Fix the tag_demultiplex column of the metadata CSV."
                )
            self.tag_to_sample[tag] = sample
            self.tagrc_to_sample[reverse_complement(tag)] = sample
        self.tag_lengths = sorted({len(t) for t in self.tag_to_sample})
        n = PRIMER_ANCHOR_LEN
        # 5' start of a primer, and the 3' end of a primer's reverse complement.
        self._primer_5p = [_iupac_regex(p[:n]) for p in (forward_primer, reverse_primer)]
        self._primer_rc_3p = [
            _iupac_regex(reverse_complement(p)[-n:]) for p in (forward_primer, reverse_primer)
        ]
        self._max_tag = max(self.tag_lengths) if self.tag_lengths else 0

    def tags_in_read(self, seq: str) -> Set[str]:
        """Samples whose tag sits next to a primer at either end of one read.

        Args:
            seq: Read sequence (as written by tag demultiplexing).

        Returns:
            Sample names found: a tag directly before a primer near the read start,
            and/or a tag reverse complement directly after the read's last primer
            reverse complement. Empty when none is found.
        """
        found: Set[str] = set()
        head = seq[: MAX_5P_OFFSET + self._max_tag + PRIMER_ANCHOR_LEN]
        for rx in self._primer_5p:
            m = rx.search(head)
            if m and m.start() > 0:
                for L in self.tag_lengths:
                    if m.start() >= L:
                        s = self.tag_to_sample.get(seq[m.start() - L : m.start()])
                        if s is not None:
                            found.add(s)
        # The read-through end: the far tag follows the last primer reverse
        # complement. Search the whole read, not a fixed window at its end: after
        # the far tag the read can run on into adapter sequence for any length.
        for rx in self._primer_rc_3p:
            last: Optional[re.Match] = None
            for last in rx.finditer(seq):
                pass
            if last is not None:
                end = last.end()
                for L in self.tag_lengths:
                    s = self.tagrc_to_sample.get(seq[end : end + L])
                    if s is not None:
                        found.add(s)
        return found

    def classify(self, sample: str, r2tag: Optional[str], r1_seq: str, r2_seq: str) -> str:
        """Classify one pair assigned to ``sample`` by its R1 tag.

        Args:
            sample: Sample the pair was assigned to (from R1).
            r2tag: Sample name of the tag cutadapt matched on R2, or ``None``.
            r1_seq: R1 sequence.
            r2_seq: R2 sequence.

        Returns:
            ``"agree"``, ``"r1_only"`` or ``"disagree"``.
        """
        others = self.tags_in_read(r1_seq) | self.tags_in_read(r2_seq)
        if r2tag is not None:
            others.add(r2tag)
        if not others:
            return "r1_only"
        return "agree" if others == {sample} else "disagree"


def parse_tag_annotation(name: str) -> Tuple[str, Optional[str], Optional[str]]:
    """Split a read name written with :data:`RENAME_TEMPLATE`.

    Args:
        name: Full read name (header without ``@``).

    Returns:
        ``(original_name, r1tag, r2tag)``; a tag is ``None`` when cutadapt found
        none, and both are ``None`` when the name carries no annotation.
    """
    m = _RE_TAG_ANNOTATION.search(name)
    if m is None:
        return name, None, None
    r1, r2 = m.group(1), m.group(2)
    return (
        name[: m.start()],
        None if r1 == _NO_ADAPTER else r1,
        None if r2 == _NO_ADAPTER else r2,
    )


def check_tags_agreement(
    r1_input: Union[str, Path],
    r2_input: Union[str, Path],
    r1_output: Union[str, Path],
    r2_output: Union[str, Path],
    sample: str,
    checker: TagsAgreementChecker,
) -> TagsAgreementCounts:
    """Keep the pairs of one sample whose tags agree; drop the others.

    The ``r1tag=``/``r2tag=`` annotation added by tag demultiplexing is removed
    from the headers of the written reads.

    Args:
        r1_input: The sample's demultiplexed R1 FASTQ (gzipped).
        r2_input: The sample's demultiplexed R2 FASTQ (gzipped).
        r1_output: Kept R1 reads (gzipped).
        r2_output: Kept R2 reads (gzipped).
        sample: The sample name (the R1 tag's name).
        checker: The library's :class:`TagsAgreementChecker`.

    Returns:
        The pair counts.
    """
    counts = TagsAgreementCounts()
    with dnaio.open(r1_input, r2_input) as reader, dnaio.open(
        r1_output, r2_output, mode="w", compression_level=1
    ) as writer:
        for rec1, rec2 in reader:
            counts.pairs_in += 1
            name1, _, r2tag = parse_tag_annotation(rec1.name)
            name2, _, _ = parse_tag_annotation(rec2.name)
            verdict = checker.classify(sample, r2tag, rec1.sequence, rec2.sequence)
            if verdict == "disagree":
                counts.disagree += 1
                continue
            if verdict == "agree":
                counts.agree += 1
            else:
                counts.r1_only += 1
            rec1.name, rec2.name = name1, name2
            writer.write(rec1, rec2)
    return counts


DEMUX_COUNTS_COLUMNS: List[str] = [
    "sample", "library", "tag_assigned", "tags_checked", "agree", "r1_only",
    "disagree", "tags_agreed", "orient_fwd", "orient_rev",
]


def write_demux_counts(path: Union[str, Path], row: Dict[str, object]) -> None:
    """Write one sample's demultiplex counts as a two-line TSV.

    Args:
        path: Output TSV (``<sample>_demux_counts.tsv``).
        row: Values keyed by :data:`DEMUX_COUNTS_COLUMNS`; missing keys are empty.
    """
    vals = ["" if row.get(c) is None else str(row.get(c)) for c in DEMUX_COUNTS_COLUMNS]
    Path(path).write_text(
        "\t".join(DEMUX_COUNTS_COLUMNS) + "\n" + "\t".join(vals) + "\n", encoding="utf-8"
    )

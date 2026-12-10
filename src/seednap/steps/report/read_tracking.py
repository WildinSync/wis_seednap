"""Per-sample read/sequence tracking across pipeline steps.

Assembles the classic eDNA "read tracking" table -- how many reads/sequences
survive each step -- from artifacts the pipeline already writes:

- **raw / trimmed** come from the per-sample Cutadapt logs
  (``<sample>_trim_pass1.txt`` / ``_trim_pass2.txt``); when a sample has no
  pass-1 log, **raw** is counted directly from its raw R1 FASTQ (``raw_dir``);
- **after ligation demultiplexing** (``demux_logs_dir``), **raw** is the read
  pairs assigned to the sample by its tag (``<sample>_primer_round1.txt``) and a
  **primer_found** step follows it: the pairs carrying the primers in either
  orientation, i.e. what the trim step received. Library-level tag assignment
  (``<library>_demultiplex.txt``) feeds :meth:`ReadTrackingBuilder.demux_summary`;
- **DADA2 path** (``filtered -> denoised -> merged -> nonchim``) comes from the
  ``track_reads.csv`` emitted by ``seednap/scripts/dada2_process.R``;
- **SWARM path** (``clustered``) comes from per-sample column sums of
  ``otu_table.csv``.

The reported chain adapts to the method (``DADA2_STEPS`` vs ``SWARM_STEPS``).

Design rule (the no-silent-fallbacks policy): a count that cannot be measured is recorded
as *absent* (``pandas.NA``), never as a silent ``0``. "Absent" and "genuinely
zero" are distinguished, and an absent count raises a ``[WARN]`` so a broken
measurement is never mistaken for real data loss.
"""

import gzip
import re
from glob import escape as glob_escape
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Union, cast

import pandas as pd

from seednap.steps.trimming.cutadapt_runner import RE_PAIRS_PROCESSED, RE_PAIRS_WRITTEN
from seednap.utils.logging import get_logger

logger = get_logger(__name__)

DADA2_STEPS = ["raw", "trimmed", "filtered", "denoised", "merged", "nonchim"]
SWARM_STEPS = ["raw", "trimmed", "clustered"]
# After ligation demultiplexing there is no per-sample raw count: the chain starts
# at the pairs assigned to the sample by its tag, then (when the tags agreement check
# ran) the pairs whose tags agree, then the pairs carrying the primers.
DEMUX_FIRST_STEP = "tag_assigned"
TAGS_STEP = "tags_agreed"
DEMUX_STEP = "primer_found"
# Extra per-sample columns of a ligation run (not steps): pairs kept by primer
# detection in each orientation, and the share of final R1 reads starting with
# the forward primer (the check that the R1/R2 re-orientation worked).
DEMUX_EXTRA_COLUMNS = ["orient_fwd", "orient_rev", "pct_R1_fwd_primer"]
_RE_R1_WITH_ADAPTER = re.compile(r"Read 1 with adapter:\s+([\d,]+)")

# Cutadapt summary lines (numbers carry thousands separators, e.g. 705,447).
_RE_PROCESSED = RE_PAIRS_PROCESSED
_RE_WRITTEN = RE_PAIRS_WRITTEN
# Cutadapt prints this instead of the count lines when handed an empty FASTQ.
_NO_READS_MARKER = "No reads processed!"


def _log_reports_empty_input(path: Path) -> bool:
    """True if a Cutadapt log reports an empty input (``No reads processed!``).

    Cutadapt omits its usual ``Total read pairs processed:`` / ``Pairs written``
    summary lines when the input FASTQ has no reads, printing ``No reads
    processed!`` instead. That is a measured count of zero, not a missing
    measurement, so callers treat it as 0 rather than an absent value (which
    would otherwise surface as a misleading "not measured" warning and an NA).

    Args:
        path: Path to a per-sample Cutadapt log file.

    Returns:
        True if the log exists and reports an empty input; False otherwise
        (including when the file cannot be read).
    """
    try:
        return _NO_READS_MARKER in path.read_text()
    except OSError:
        return False


def _parse_int(text: str) -> int:
    """Parse an integer that may carry thousands separators (e.g. ``705,447``).

    Cutadapt prints read counts with comma thousands separators; this strips
    them so the count can be used arithmetically.

    Args:
        text: The numeric substring captured from a Cutadapt log line, possibly
            containing commas as thousands separators (e.g. ``"705,447"``).

    Returns:
        The value as a plain ``int`` (e.g. ``705447``).

    Raises:
        ValueError: If ``text`` is not a valid integer once commas are removed.
    """
    return int(text.replace(",", ""))


def _first_match(path: Path, pattern: re.Pattern) -> Optional[int]:
    """Return the first integer matched by ``pattern`` in ``path``, or None.

    Scans a Cutadapt log line by line and returns the first captured count
    (e.g. total read pairs processed, or pairs written), parsed as an integer.

    Args:
        path: Path to a per-sample Cutadapt log file to scan.
        pattern: Compiled regular expression whose first capture group holds the
            count to extract (with optional comma thousands separators).

    Returns:
        The first matched count as an ``int``, or ``None`` if the file cannot be
        read or no line matches the pattern. An unreadable file is reported as a
        ``[WARN]`` (the no-silent-fallbacks policy) before returning ``None``.

    Raises:
        ValueError: If a matched substring is not a valid integer (propagated
            from :func:`_parse_int`).
    """
    try:
        with path.open(encoding="utf-8", errors="replace") as handle:
            for line in handle:
                m = pattern.search(line)
                if m:
                    return _parse_int(m.group(1))
    except OSError as exc:
        logger.warning(
            f"[WARN] read_tracking: expected=readable Cutadapt log, "
            f"got=unreadable ({path.name}: {exc}), fallback=absent",
        )
        return None
    return None


_R1_PATTERNS = ("{s}_R1*.fastq.gz", "{s}_R1*.fastq", "{s}.R1.fastq.gz", "{s}.R1.fastq")


def _count_fastq_reads(path: Path) -> int:
    """Number of reads in a (possibly gzipped) FASTQ file: line count / 4.

    Args:
        path: FASTQ file, gzipped when its name ends in ``.gz``.

    Returns:
        The number of 4-line FASTQ records.

    Raises:
        OSError: If the file cannot be read or decompressed.
    """
    opener = gzip.open if path.name.endswith(".gz") else open
    lines = 0
    last = b"\n"
    with opener(path, "rb") as handle:
        while chunk := handle.read(1 << 20):
            lines += chunk.count(b"\n")
            last = chunk[-1:]
    if last != b"\n":  # final record without a trailing newline
        lines += 1
    return lines // 4


class ReadTrackingBuilder:
    """Build the per-sample read-tracking table from on-disk artifacts.

    The read-tracking table is the standard eDNA quality-control summary that
    follows how many reads/sequences survive each pipeline step for every
    sample, from raw FASTQ through primer trimming and on to either the DADA2
    ASV chain or the SWARM OTU chain. A sharp drop at one step (or low overall
    retention) flags a sample worth inspecting before downstream analysis.

    Pass ``dada2_dir`` for the DADA2 chain or ``swarm_otu_table`` for the SWARM
    chain; with neither, only raw/trimmed are reported.
    """

    def __init__(
        self,
        marker: str,
        logs_dir: Union[str, Path],
        dada2_dir: Optional[Union[str, Path]] = None,
        swarm_otu_table: Optional[Union[str, Path]] = None,
        raw_dir: Optional[Union[str, Path]] = None,
        warn_below_retention_pct: float = 30.0,
        warn_step_loss_pct: float = 70.0,
        demux_logs_dir: Optional[Union[str, Path]] = None,
    ) -> None:
        """Configure the builder and select the per-step chain to report.

        Args:
            marker: Marker name (e.g. ``"teleo"``, ``"mifish"``) used in output
                labels; identifies the metabarcoding locus being processed.
            logs_dir: Directory holding the per-sample Cutadapt logs
                (``<sample>_trim_pass1.txt`` / ``_trim_pass2.txt``) from which
                the raw and trimmed counts are read.
            dada2_dir: Directory holding the DADA2 artifacts
                (``track_reads.csv`` and ``feature_counts.csv``). When provided,
                the DADA2 chain (raw -> trimmed -> filtered -> denoised ->
                merged -> nonchim) is reported.
            swarm_otu_table: Path to the SWARM ``otu_table.csv``. When provided
                (and ``dada2_dir`` is not), the SWARM chain (raw -> trimmed ->
                clustered) is reported. ``dada2_dir`` takes precedence if both
                are given.
            raw_dir: Directory holding the raw ``<sample>_R1*.fastq[.gz]`` files the
                trim step read. When a sample has no pass-1 Cutadapt log, its raw
                count is the number of reads in its R1 FASTQ here (with a ``[WARN]``).
                ``None`` leaves such a sample's raw count NA.
            warn_below_retention_pct: Overall-retention threshold, in percent of
                raw reads surviving to the final step; samples below it raise a
                low-retention ``[WARN]``. Defaults to 30.0.
            warn_step_loss_pct: Per-step loss threshold, in percent of reads lost
                between two consecutive steps; a larger drop raises a ``[WARN]``.
                Defaults to 70.0.
            demux_logs_dir: Directory holding the ligation demultiplex reports
                (``<library>_demultiplex.txt``, ``<sample>_primer_round1.txt`` /
                ``_primer_round2.txt`` and ``<sample>_demux_counts.tsv``). When it
                exists, the first step is ``tag_assigned`` (the pairs assigned to
                the sample by its tag; there is no per-sample raw count in a
                multiplexed library), followed by ``tags_agreed`` (when the tags
                agreement check ran) and ``primer_found``, then ``trimmed``.
        """
        self.marker = marker
        self.logs_dir = Path(logs_dir)
        self.dada2_dir = Path(dada2_dir) if dada2_dir else None
        self.swarm_otu_table = Path(swarm_otu_table) if swarm_otu_table else None
        self.raw_dir = Path(raw_dir) if raw_dir else None
        self.warn_below_retention_pct = warn_below_retention_pct
        self.warn_step_loss_pct = warn_step_loss_pct
        self.demux_logs_dir = (
            Path(demux_logs_dir)
            if demux_logs_dir and Path(demux_logs_dir).is_dir()
            else None
        )
        if self.dada2_dir is not None:
            steps = DADA2_STEPS
        elif self.swarm_otu_table is not None:
            steps = SWARM_STEPS
        else:
            steps = ["raw", "trimmed"]
        self._demux_tsv = self._read_demux_tsvs()
        if self.demux_logs_dir is not None:
            agreement = any(r.get("tags_checked") for r in self._demux_tsv.values())
            steps = [
                DEMUX_FIRST_STEP, *([TAGS_STEP] if agreement else []), DEMUX_STEP, *steps[1:]
            ]
        self.steps = list(steps)
        # Retention is measured from this step (raw, or tag_assigned after demux).
        self.first_step = self.steps[0]

    def _read_demux_tsvs(self) -> Dict[str, Dict[str, object]]:
        """Read the per-sample ``<sample>_demux_counts.tsv`` written by ligation demux.

        Returns:
            Mapping of sample name to its row (ints for counts, ``None`` when
            empty, ``tags_checked`` as bool); empty when there are no such files
            (no demux, or a run made before they existed).
        """
        rows: Dict[str, Dict[str, object]] = {}
        if self.demux_logs_dir is None:
            return rows
        for path in sorted(self.demux_logs_dir.glob("*_demux_counts.tsv")):
            try:
                df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
            except (pd.errors.EmptyDataError, OSError) as exc:
                logger.warning(
                    f"[WARN] read_tracking: expected=readable {path.name}, got=unreadable "
                    f"({exc}), fallback=counts from the cutadapt reports",
                )
                continue
            if df.empty or "sample" not in df.columns:
                continue
            raw_row = df.iloc[0].to_dict()
            row: Dict[str, object] = {}
            for key, val in raw_row.items():
                if key in ("sample", "library"):
                    row[key] = val
                elif key == "tags_checked":
                    row[key] = str(val).strip().lower() == "true"
                else:
                    row[key] = int(val) if str(val).strip() != "" else None
            rows[str(row["sample"])] = row
        return rows

    # ------------------------------------------------------------------
    # Count sources
    # ------------------------------------------------------------------

    def _trim_counts(self) -> Dict[str, Dict[str, Optional[int]]]:
        """Per-sample raw (pass1 processed) and trimmed (pass2 written) counts.

        Reads the two-pass Cutadapt primer-trimming logs: ``raw`` is the total
        read pairs entering pass 1, ``trimmed`` is the pairs that passed filters
        and were written by pass 2 (i.e. reads that carried the expected primer).

        Returns:
            Mapping of sample name to ``{"raw": int|None, "trimmed": int|None}``.
            A count is ``None`` when its log is missing or the expected line is
            not found; a missing log directory yields an empty mapping. Each such
            gap is reported as a ``[WARN]`` (the no-silent-fallbacks policy).
        """
        counts: Dict[str, Dict[str, Optional[int]]] = {}
        if not self.logs_dir.is_dir():
            logger.warning(
                f"[WARN] read_tracking: expected=trim log dir, "
                f"got=missing ({self.logs_dir}), fallback=no raw/trimmed counts",
            )
            return counts
        for pass1 in sorted(self.logs_dir.glob("*_trim_pass1.txt")):
            sample = pass1.name[: -len("_trim_pass1.txt")]
            pass2 = self.logs_dir / f"{sample}_trim_pass2.txt"
            raw = _first_match(pass1, _RE_PROCESSED)
            if raw is None and _log_reports_empty_input(pass1):
                raw = 0  # empty input FASTQ: a measured zero, not a missing count
            trimmed = _first_match(pass2, _RE_WRITTEN) if pass2.exists() else None
            if trimmed is None and pass2.exists():
                if _log_reports_empty_input(pass2):
                    trimmed = 0
                else:
                    logger.warning(
                        f"[WARN] read_tracking: expected='Pairs written' in {pass2.name}, "
                        f"got=not found, fallback=absent",
                    )
            # Pass 1 trims the forward primer from R1 (-g): after a ligation
            # demux, "Read 1 with adapter" / processed is the share of reads whose
            # R1 is forward-oriented.
            r1_fwd = _first_match(pass1, _RE_R1_WITH_ADAPTER)
            counts[sample] = {"raw": raw, "trimmed": trimmed, "r1_fwd": r1_fwd}
        return counts

    def aggregate_trim_loss(self) -> Optional[Tuple[int, int, float]]:
        """Run-level read loss across primer trimming, for an early data-loss check.

        Aggregates the per-sample two-pass Cutadapt counts (see :meth:`_trim_counts`)
        into run totals and the overall fraction of reads discarded by primer
        trimming. Only samples that have *both* a raw and a trimmed count are
        included, so a sample with an unparsable log neither inflates nor deflates
        the ratio. This lets the orchestrator flag a catastrophic but fixable trim
        loss (e.g. already-primer-trimmed input fed into the discard-untrimmed path)
        right after trimming, before the long downstream steps, instead of only as a
        per-sample note in the final report.

        Returns:
            ``(raw_total, trimmed_total, loss_pct)`` where ``loss_pct`` is the percent
            of reads discarded (``0`` = none lost, ``100`` = all lost), or ``None``
            when no sample has a measurable raw and trimmed count (e.g. the logs are
            missing). A missing measurement is already reported as a ``[WARN]`` by
            :meth:`_trim_counts`.
        """
        counts = self._trim_counts()
        pairs = [
            (c["raw"], c["trimmed"])
            for c in counts.values()
            if c["raw"] is not None and c["trimmed"] is not None
        ]
        raw_total = sum(r for r, _ in pairs)
        trimmed_total = sum(t for _, t in pairs)
        if not pairs or raw_total <= 0:
            return None
        loss_pct = (1 - trimmed_total / raw_total) * 100
        return raw_total, trimmed_total, loss_pct

    def _demux_counts(self) -> Dict[str, Dict[str, Optional[int]]]:
        """Per-sample ligation demux counts: tag-assigned, tags-agreed, primer-found.

        Primer detection runs twice on each sample's reads (expected and reverse
        orientation): round 1's input is the pairs entering primer detection, and
        the pairs written by round 1 (``orient_fwd``) and round 2 (``orient_rev``)
        together are the pairs carrying the primers (``primer_found``), which the
        trim step then receives. The tag-assigned and tags-agreed counts come from
        ``<sample>_demux_counts.tsv``; for a run without that file, round 1's
        input is used as ``tag_assigned``.

        Returns:
            Mapping of sample name to ``tag_assigned``, ``tags_agreed``,
            ``primer_found``, ``orient_fwd`` and ``orient_rev`` (``None`` when
            unmeasured); empty when there are no demux reports.
        """
        counts: Dict[str, Dict[str, Optional[int]]] = {}
        if self.demux_logs_dir is None:
            return counts
        for round1 in sorted(self.demux_logs_dir.glob("*_primer_round1.txt")):
            sample = round1.name[: -len("_primer_round1.txt")]
            round2 = self.demux_logs_dir / f"{sample}_primer_round2.txt"
            kept: List[Optional[int]] = []
            for log in (round1, round2):
                n = _first_match(log, _RE_WRITTEN) if log.exists() else None
                if n is None and log.exists() and _log_reports_empty_input(log):
                    n = 0  # empty input FASTQ: a measured zero, not a missing count
                kept.append(n)
            found = None if None in kept else sum(cast(List[int], kept))
            if found is None:
                logger.warning(
                    f"[WARN] read_tracking {sample}: expected='Pairs written' in both "
                    f"primer-detection reports, got=missing, fallback=primer_found NA",
                )
            entering = _first_match(round1, _RE_PROCESSED)
            if entering is None and _log_reports_empty_input(round1):
                entering = 0
            tsv = self._demux_tsv.get(sample, {})
            checked = bool(tsv.get("tags_checked"))
            tag_assigned = cast(Optional[int], tsv.get("tag_assigned"))
            counts[sample] = {
                DEMUX_FIRST_STEP: tag_assigned if tag_assigned is not None else entering,
                TAGS_STEP: entering if checked else None,
                DEMUX_STEP: found,
                "orient_fwd": kept[0],
                "orient_rev": kept[1],
            }
        return counts

    def demux_summary(self) -> pd.DataFrame:
        """Library-level ligation demux summary.

        Read pairs and tag-assigned pairs come from ``<library>_demultiplex.txt``;
        the tags-agreement and primer-found totals are summed from the samples'
        ``<sample>_demux_counts.tsv`` (NA for a run made before those files
        existed).

        Returns:
            DataFrame with columns ``library``, ``read_pairs`` (pairs in the
            multiplexed library), ``assigned`` (pairs matching a sample tag),
            ``pct_assigned``, ``tags_disagree`` (pairs discarded because another
            tag names a different sample), ``primer_found`` (pairs carrying the
            primers in either orientation) and ``pct_primer_found`` (of the
            assigned pairs); empty when there are no demux reports.
        """
        cols = ["library", "read_pairs", "assigned", "pct_assigned",
                "tags_disagree", "primer_found", "pct_primer_found"]
        if self.demux_logs_dir is None:
            return pd.DataFrame(columns=cols)
        # A library total is NA as soon as one of its samples lacks the count
        # (e.g. the tags agreement check did not run), never a partial sum.
        per_lib: Dict[str, Dict[str, Optional[int]]] = {}
        for row in self._demux_tsv.values():
            acc = per_lib.setdefault(str(row.get("library", "")),
                                     {"tags_disagree": 0, "primer_found": 0})
            fwd, rev = row.get("orient_fwd"), row.get("orient_rev")
            values = {
                "tags_disagree": row.get("disagree") if row.get("tags_checked") else None,
                "primer_found": (None if fwd is None or rev is None
                                 else cast(int, fwd) + cast(int, rev)),
            }
            for key, val in values.items():
                prev = acc[key]
                acc[key] = None if prev is None or val is None else prev + cast(int, val)
        rows: List[Dict[str, object]] = []
        for log in sorted(self.demux_logs_dir.glob("*_demultiplex.txt")):
            library = log.name[: -len("_demultiplex.txt")]
            total = _first_match(log, _RE_PROCESSED)
            assigned = _first_match(log, _RE_WRITTEN)
            pct = round(assigned / total * 100, 2) if total and assigned is not None else pd.NA
            lib = per_lib.get(library, {})
            disagree, found = lib.get("tags_disagree"), lib.get("primer_found")
            rows.append({
                "library": library,
                "read_pairs": total if total is not None else pd.NA,
                "assigned": assigned if assigned is not None else pd.NA,
                "pct_assigned": pct,
                "tags_disagree": disagree if disagree is not None else pd.NA,
                "primer_found": found if found is not None else pd.NA,
                "pct_primer_found": (round(found / assigned * 100, 2)
                                     if found is not None and assigned else pd.NA),
            })
        return pd.DataFrame(rows, columns=cols)

    def write_demux_summary(
        self, output_dir: Union[str, Path], summary_df: Optional[pd.DataFrame] = None
    ) -> Optional[Path]:
        """Write ``demux_summary.csv`` (per-library tag assignment) when demux ran.

        Args:
            output_dir: Directory to write into; created if missing.
            summary_df: Optional pre-built table from :meth:`demux_summary`.

        Returns:
            The written path, or ``None`` when there is nothing to write.
        """
        if summary_df is None:
            summary_df = self.demux_summary()
        if summary_df.empty:
            return None
        out_dir = Path(output_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        csv_path = out_dir / "demux_summary.csv"
        summary_df.to_csv(csv_path, index=False)
        logger.info(f"Wrote demultiplex summary: {csv_path}")
        return csv_path

    def _raw_fastq_count(self, sample: str) -> Optional[int]:
        """Count a sample's raw read pairs from its R1 FASTQ under ``raw_dir``.

        Fallback for a sample with no pass-1 Cutadapt log (e.g. logs deleted, or
        trimming re-run for a subset). Searches the top level of ``raw_dir``, then
        its subdirectories (per-library layout), like the trim step's discovery.
        Several matching R1 files (e.g. one per lane) are summed.

        Args:
            sample: Sample name, as used in the trim log and DADA2 file names.

        Returns:
            The raw read-pair count, or ``None`` when ``raw_dir`` is unset or no
            readable R1 FASTQ is found. Every outcome is reported as a ``[WARN]``.
        """
        if self.raw_dir is None or not self.raw_dir.is_dir():
            return None
        files: List[Path] = []
        for finder in (self.raw_dir.glob, self.raw_dir.rglob):
            for pattern in _R1_PATTERNS:
                files.extend(finder(pattern.format(s=glob_escape(sample))))
            if files:
                break
        files = sorted(set(files))
        if not files:
            logger.warning(
                f"[WARN] read_tracking {sample}: expected=Cutadapt pass-1 log or raw R1 "
                f"FASTQ in {self.raw_dir}, got=neither, fallback=raw NA",
            )
            return None
        try:
            total = sum(_count_fastq_reads(f) for f in files)
        except (OSError, EOFError) as exc:
            logger.warning(
                f"[WARN] read_tracking {sample}: expected=readable raw FASTQ, "
                f"got=unreadable ({exc}), fallback=raw NA",
            )
            return None
        logger.warning(
            f"[WARN] read_tracking {sample}: expected=Cutadapt pass-1 log in "
            f"{self.logs_dir}, got=missing, fallback=raw={total:,} counted from "
            f"{', '.join(f.name for f in files)}",
        )
        return total

    def _dada2_counts(self) -> pd.DataFrame:
        """Read the DADA2 ``track_reads.csv`` (filtered/denoised/merged/nonchim).

        Loads the per-sample read counts that DADA2 records as reads pass through
        quality filtering, denoising (error-model correction), paired-end merging,
        and chimera removal (``nonchim``: reads remaining after suspected PCR
        chimeras are discarded).

        Returns:
            DataFrame indexed by sample name with the DADA2 per-step columns
            (typically ``input``, ``filtered``, ``denoised``, ``merged``,
            ``nonchim``). An empty DataFrame is returned when the file is
            missing, empty, or lacks a ``sample`` column; each case is reported
            as a ``[WARN]`` (the no-silent-fallbacks policy).
        """
        # Only called when dada2_dir is set (see build()); narrow for the type checker.
        track = cast(Path, self.dada2_dir) / "track_reads.csv"
        if not track.exists():
            logger.warning(
                f"[WARN] read_tracking: expected=DADA2 track_reads.csv, "
                f"got=missing ({track}), fallback=no per-step DADA2 counts",
            )
            return pd.DataFrame()
        try:
            df = pd.read_csv(track)
        except pd.errors.EmptyDataError:
            logger.warning(
                f"[WARN] read_tracking: expected=DADA2 track_reads.csv with data, "
                f"got=empty ({track}), fallback=no per-step DADA2 counts",
            )
            return pd.DataFrame()
        if "sample" not in df.columns:
            logger.warning(
                f"[WARN] read_tracking: expected='sample' column in {track.name}, "
                f"got={list(df.columns)}, fallback=skip DADA2 counts",
            )
            return pd.DataFrame()
        return df.set_index("sample")

    def _swarm_counts(self) -> Dict[str, int]:
        """Per-sample 'clustered' reads = column sums of ``otu_table.csv``.

        In the SWARM path, sequences are clustered into OTUs and the OTU table
        holds per-sample read counts per OTU. Summing each sample's column gives
        the total reads that ended up assigned to a cluster for that sample.

        Returns:
            Mapping of sample name to its total clustered read count (``int``).
            An empty mapping is returned when the OTU table is missing or
            unreadable; that case is reported as a ``[WARN]`` (the
            no-silent-fallbacks policy). Non-numeric cells are coerced to NaN and
            so do not contribute to a sample's sum.
        """
        # Only called when swarm_otu_table is set (see build()); narrow for the checker.
        table = cast(Path, self.swarm_otu_table)
        if not table.exists():
            logger.warning(
                f"[WARN] read_tracking: expected=SWARM otu_table.csv, "
                f"got=missing ({table}), fallback=no clustered counts",
            )
            return {}
        try:
            df = pd.read_csv(table)
        except (pd.errors.EmptyDataError, OSError) as exc:
            logger.warning(
                f"[WARN] read_tracking: expected=readable otu_table.csv, "
                f"got=unreadable ({table}: {exc}), fallback=no clustered counts",
            )
            return {}
        # First column is the sequence/OTU id; the rest are per-sample counts.
        sample_cols = [c for c in df.columns[1:]]
        sums = df[sample_cols].apply(pd.to_numeric, errors="coerce").sum()
        return {str(k): int(v) for k, v in sums.items()}

    # ------------------------------------------------------------------
    # Assembly
    # ------------------------------------------------------------------

    def build(self) -> pd.DataFrame:
        """Assemble the per-sample tracking table; missing counts stay ``NA``.

        Merges the raw/trimmed counts from the Cutadapt logs with the chain-
        specific counts (DADA2 per-step or SWARM clustered) and computes the
        fraction of raw reads surviving to the final step. Counts that could not
        be measured remain ``pandas.NA`` and are never silently filled with zero,
        so genuine read loss is distinguishable from a broken measurement.

        Returns:
            DataFrame with one row per sample and columns ``sample``, the per-step
            count columns for the active chain (``DADA2_STEPS`` or
            ``SWARM_STEPS``, e.g. ``raw``, ``trimmed``, ... , final step), and
            ``pct_retained`` (final-step reads as a percentage of raw, rounded to
            two decimals; ``NaN`` when raw or final is unmeasured). When no
            samples are found an empty DataFrame with those columns is returned
            and a ``[WARN]`` is emitted.
        """
        trim = self._trim_counts()
        demux = self._demux_counts()
        dada = self._dada2_counts() if self.dada2_dir is not None else pd.DataFrame()
        swarm = self._swarm_counts() if self.swarm_otu_table is not None else {}

        samples = sorted(set(trim) | set(demux) | set(dada.index.astype(str)) | set(swarm))
        if not samples:
            logger.warning(
                "[WARN] read_tracking: expected=samples from logs/track, "
                "got=none, fallback=empty table",
            )
            return pd.DataFrame(columns=["sample", *self.steps, "pct_retained"])

        rows: List[Dict[str, object]] = []
        for sample in samples:
            row: Dict[str, object] = {"sample": sample}
            t = trim.get(sample, {})
            row["raw"] = t.get("raw")
            row["trimmed"] = t.get("trimmed")
            if self.demux_logs_dir is not None:
                # The trim step's input is the primer-found reads (its pass-1
                # input); the chain starts at the pairs assigned by tag.
                dm = demux.get(sample, {})
                trim_in = row.pop("raw")
                row[DEMUX_STEP] = trim_in if trim_in is not None else dm.get(DEMUX_STEP)
                row[DEMUX_FIRST_STEP] = dm.get(DEMUX_FIRST_STEP)
                if TAGS_STEP in self.steps:
                    row[TAGS_STEP] = dm.get(TAGS_STEP)
                if row[DEMUX_FIRST_STEP] is None:
                    logger.warning(
                        f"[WARN] read_tracking {sample}: expected=primer-detection "
                        f"report in {self.demux_logs_dir}, got=missing, "
                        f"fallback={DEMUX_FIRST_STEP} NA",
                    )
                row["orient_fwd"] = dm.get("orient_fwd")
                row["orient_rev"] = dm.get("orient_rev")
                r1_fwd = t.get("r1_fwd")
                row["pct_R1_fwd_primer"] = (
                    round(r1_fwd / cast(int, trim_in) * 100, 2)
                    if r1_fwd is not None and trim_in else pd.NA
                )
            elif row["raw"] is None:
                row["raw"] = self._raw_fastq_count(sample)
            if self.dada2_dir is not None:
                if sample in dada.index:
                    d = dada.loc[sample]
                    # DADA2 'input' == reads handed to filterAndTrim (the trimmed
                    # reads); use it only as a fallback if the trim log was absent.
                    if row["trimmed"] is None and "input" in d and pd.notna(d["input"]):
                        logger.warning(
                            f"[WARN] read_tracking {sample}: expected=trim-log "
                            f"trimmed count, got=absent, fallback=DADA2 input "
                            f"({int(d['input'])})"
                        )
                        row["trimmed"] = int(d["input"])
                    for step in ("filtered", "denoised", "merged", "nonchim"):
                        row[step] = int(d[step]) if step in d and pd.notna(d[step]) else pd.NA
                else:
                    for step in ("filtered", "denoised", "merged", "nonchim"):
                        row[step] = pd.NA
            elif self.swarm_otu_table is not None:
                row["clustered"] = swarm.get(sample, pd.NA)
            rows.append(row)

        extra = DEMUX_EXTRA_COLUMNS if self.demux_logs_dir is not None else []
        df = pd.DataFrame(rows, columns=["sample", *self.steps, *extra])
        # % of the first step's reads (raw, or tag_assigned after a ligation demux)
        # surviving to the final step of this method.
        first = pd.to_numeric(df[self.first_step], errors="coerce")
        final = pd.to_numeric(df[self.steps[-1]], errors="coerce")
        df.insert(1 + len(self.steps), "pct_retained", (final / first * 100).round(2))
        return df

    # ------------------------------------------------------------------
    # Warnings + output
    # ------------------------------------------------------------------

    def warnings(self, df: pd.DataFrame, log: bool = True) -> List[str]:
        """Data-loss + measurement warnings.

        Inspects the tracking table for three concerns: counts that are absent
        (unmeasured) at any step, samples whose overall retention falls below
        ``warn_below_retention_pct``, and any single step that drops more than
        ``warn_step_loss_pct`` of the reads it received. These are the signals a
        biologist uses to spot a failed extraction, a primer-mismatch sample, or
        an over-aggressive filter.

        When ``log`` is true (pipeline runs), each is emitted as a ``[WARN]`` to
        the configured logger so it lands in the run log (the no-silent-fallbacks policy).
        The standalone CLI passes ``log=False`` to avoid flooding the console --
        the same messages appear in the HTML report's "Notable events".

        Args:
            df: Per-sample tracking table as produced by :meth:`build` (must
                contain the per-step columns, ``sample``, and ``pct_retained``).
            log: When True, also emit each message via the configured logger at
                WARNING level. Defaults to True.

        Returns:
            List of warning message strings (each prefixed ``[WARN]``), in
            sample-then-check order. Empty if nothing was flagged.
        """
        msgs: List[str] = []
        for _, r in df.iterrows():
            sample = r["sample"]
            absent = [s for s in self.steps if pd.isna(r[s])]
            if absent:
                msgs.append(
                    f"[WARN] read_tracking {sample}: expected=counts for "
                    f"{absent}, got=absent (not measured), fallback=NA "
                    f"(looked for: {self._sources(absent)})"
                )
            pr = r["pct_retained"]
            if pd.notna(pr) and pr < self.warn_below_retention_pct:
                msgs.append(
                    f"[WARN] read_tracking {sample}: low overall retention "
                    f"{pr:.1f}% < {self.warn_below_retention_pct:.0f}% "
                    f"({self.first_step}={r[self.first_step]} -> "
                    f"{self.steps[-1]}={r[self.steps[-1]]})"
                )
            for a, b in zip(self.steps, self.steps[1:]):
                va, vb = r[a], r[b]
                if pd.notna(va) and pd.notna(vb) and va > 0:
                    loss = (1 - vb / va) * 100
                    if loss > self.warn_step_loss_pct:
                        msgs.append(
                            f"[WARN] read_tracking {sample}: {a}->{b} dropped "
                            f"{loss:.1f}% ({va} -> {vb}), "
                            f"threshold {self.warn_step_loss_pct:.0f}%"
                        )
        if log:
            for m in msgs:
                logger.warning(m)
        return msgs

    def _sources(self, steps: List[str]) -> str:
        """Where the counts for ``steps`` are read from, for the absent-count warning.

        Args:
            steps: Step names whose counts are absent.

        Returns:
            A short ``"; "``-joined list of the files each step is read from.
        """
        src = []
        demux_steps = (DEMUX_FIRST_STEP, TAGS_STEP, DEMUX_STEP)
        if self.demux_logs_dir is not None and set(demux_steps) & set(steps):
            src.append(f"<sample>_demux_counts.tsv / _primer_round1/2.txt in "
                       f"{self.demux_logs_dir}")
            steps = [s for s in steps if s not in demux_steps]
        if {"raw", "trimmed"} & set(steps):
            s = f"<sample>_trim_pass1/2.txt in {self.logs_dir}"
            if "raw" in steps and self.raw_dir is not None:
                s += f" or <sample>_R1 FASTQ in {self.raw_dir}"
            src.append(s)
        if self.dada2_dir is not None and {"filtered", "denoised", "merged", "nonchim"} & set(steps):
            src.append(f"row in {self.dada2_dir / 'track_reads.csv'}")
        if self.swarm_otu_table is not None and "clustered" in steps:
            src.append(f"column in {self.swarm_otu_table}")
        return "; ".join(src)

    def write(
        self, output_dir: Union[str, Path], df: Optional[pd.DataFrame] = None
    ) -> Dict[str, Path]:
        """Write ``read_tracking.csv`` and a human-readable ``.txt``.

        Persists the per-sample tracking table both as machine-readable CSV and
        as an aligned plain-text table for quick human inspection.

        Pass a pre-built ``df`` to avoid recomputation. Warnings are NOT logged
        here -- call :meth:`warnings` once in the caller.

        Args:
            output_dir: Directory to write the artifacts into; created (with
                parents) if it does not exist.
            df: Optional pre-built tracking table from :meth:`build`. When
                ``None``, :meth:`build` is called to produce it.

        Returns:
            Mapping with keys ``"read_tracking_csv"`` and ``"read_tracking_txt"``
            holding the ``Path`` of each written file.
        """
        if df is None:
            df = self.build()
        out_dir = Path(output_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        csv_path = out_dir / "read_tracking.csv"
        txt_path = out_dir / "read_tracking.txt"
        df.to_csv(csv_path, index=False)
        txt_path.write_text(self._render_text(df), encoding="utf-8")
        logger.info(f"Wrote read-tracking table: {csv_path}")
        return {"read_tracking_csv": csv_path, "read_tracking_txt": txt_path}

    def _render_text(self, df: pd.DataFrame) -> str:
        """Aligned plain-text table for the ``.txt`` artifact.

        Formats counts with thousands separators, renders absent counts as
        ``"NA"``, and shows ``pct_retained`` as a percentage, for an at-a-glance
        human-readable view.

        Args:
            df: Per-sample tracking table from :meth:`build`.

        Returns:
            A single string: a titled, column-aligned table (one row per sample)
            ready to write to the ``.txt`` artifact, or a one-line "no samples
            found" message when ``df`` is empty.
        """
        if df.empty:
            return f"Read tracking ({self.marker}): no samples found.\n"
        display = df.copy()
        for col in [*self.steps, "orient_fwd", "orient_rev"]:
            if col in display.columns:
                display[col] = display[col].apply(
                    lambda v: "NA" if pd.isna(v) else f"{int(v):,}"
                )
        for col in ("pct_retained", "pct_R1_fwd_primer"):
            if col in display.columns:
                display[col] = display[col].apply(
                    lambda v: "NA" if pd.isna(v) else f"{v:.1f}%"
                )
        return f"Read tracking -- {self.marker}\n" + str(display.to_string(index=False)) + "\n"

    # ------------------------------------------------------------------
    # Step summary: run-level reads + feature (ASV/OTU) counts per step
    # ------------------------------------------------------------------
    def _feature_counts(self) -> Dict[str, Optional[int]]:
        """Per-step feature counts (number of ASVs/OTUs), only where a feature table exists.

        DADA2: read the run-level ``feature_counts.csv`` written by ``dada2_process.R``
        (the merged and non-chimeric ASV counts). SWARM: the number of OTUs (rows of the OTU
        table) at the ``clustered`` step. Read-level steps (raw/trimmed/filtered/denoised) have
        no feature table and are simply absent from the returned dict (reported as NA upstream).
        A missing or unreadable source raises a ``[WARN]`` rather than guessing (section 4).

        Returns:
            Mapping of step name to feature count (``int``), populated only for
            the stages that have a feature table: ``merged`` and ``nonchim`` for
            DADA2 (from ``feature_counts.csv``), or ``clustered`` for SWARM (the
            number of OTU-table rows). Read-level steps are omitted entirely.
            An empty mapping is returned when the source file is missing or
            unreadable; each such case is reported as a ``[WARN]``.
        """
        counts: Dict[str, Optional[int]] = {}
        if self.dada2_dir is not None:
            fc = self.dada2_dir / "feature_counts.csv"
            if not fc.exists():
                logger.warning(
                    f"[WARN] step_summary: expected=DADA2 feature_counts.csv, "
                    f"got=missing ({fc}), fallback=no per-step ASV counts",
                )
                return counts
            try:
                df = pd.read_csv(fc)
                for _, r in df.iterrows():
                    counts[str(r["step"])] = int(r["n_features"])
            except (pd.errors.EmptyDataError, OSError, KeyError, ValueError) as exc:
                logger.warning(
                    f"[WARN] step_summary: expected=readable feature_counts.csv, "
                    f"got=unreadable ({fc}: {exc}), fallback=no per-step ASV counts",
                )
        elif self.swarm_otu_table is not None:
            if not self.swarm_otu_table.exists():
                logger.warning(
                    f"[WARN] step_summary: expected=OTU table for the OTU count, "
                    f"got=missing ({self.swarm_otu_table}), fallback=no OTU count",
                )
            else:
                try:
                    counts["clustered"] = int(len(pd.read_csv(self.swarm_otu_table)))
                except (pd.errors.EmptyDataError, OSError) as exc:
                    logger.warning(
                        f"[WARN] step_summary: expected=readable OTU table, "
                        f"got=unreadable ({self.swarm_otu_table}: {exc}), fallback=no OTU count",
                    )
        return counts

    def step_summary(self, tracking_df: Optional[pd.DataFrame] = None) -> pd.DataFrame:
        """Run-level summary: total reads and feature count after each pipeline step.

        Columns: ``step``; ``total_reads`` (sum of the per-sample read-tracking counts, NA if
        no sample had a measurable count at that step); ``n_features`` (number of ASVs for the
        DADA2 path / OTUs for SWARM, populated only at the stages where a feature table exists
        -- merged and nonchim for DADA2, clustered for SWARM -- and NA at the read-level steps).

        If a step is measured for some samples but NA (unmeasured) for others, the total is the
        sum over the measured samples and a ``[WARN]`` names the step and the unmeasured samples,
        so an incomplete run total is never reported silently (the no-silent-fallbacks policy).

        Args:
            tracking_df: Optional per-sample tracking table from :meth:`build`.
                When ``None``, :meth:`build` is called to produce it.

        Returns:
            DataFrame with one row per pipeline step and columns ``step``,
            ``total_reads`` (sum of per-sample counts at that step, or ``NA`` if
            no sample had a measurable count there), and ``n_features`` (ASV/OTU
            count where a feature table exists, ``NA`` otherwise).
        """
        if tracking_df is None:
            tracking_df = self.build()
        features = self._feature_counts()
        rows: List[Dict[str, object]] = []
        for step in self.steps:
            if step in tracking_df.columns:
                vals = pd.to_numeric(tracking_df[step], errors="coerce")
                if not vals.notna().any():
                    total: object = pd.NA
                else:
                    total = int(vals.sum())  # skipna: sum over the measured samples
                    if vals.isna().any():
                        missing = tracking_df.loc[vals.isna(), "sample"].astype(str).tolist()
                        logger.warning(
                            f"[WARN] step_summary: step '{step}' total_reads={total:,} is summed "
                            f"over {int(vals.notna().sum())}/{len(vals)} samples; "
                            f"{len(missing)} unmeasured (NA): {missing[:10]}"
                            f"{' ...' if len(missing) > 10 else ''} -- run total may be incomplete",
                        )
            else:
                total = pd.NA
            rows.append(
                {"step": step, "total_reads": total, "n_features": features.get(step, pd.NA)}
            )
        return pd.DataFrame(rows, columns=["step", "total_reads", "n_features"])

    def feature_counts_per_sample(self) -> Optional[pd.DataFrame]:
        """Per-sample feature counts (ASVs/OTUs with at least one read) at each feature stage.

        DADA2: ``feature_counts_per_sample.csv`` written by ``dada2_process.R`` (columns
        ``merged`` and ``nonchim``). A run made before that file existed falls back to the
        non-chimeric table ``seqtab_clean.csv`` for ``nonchim`` (``merged`` is then absent),
        with a ``[WARN]``. SWARM: the number of OTUs with reads in each sample column of
        ``otu_table.csv`` (column ``clustered``).

        Returns:
            DataFrame with a ``sample`` column and one integer column per stage, or ``None``
            when no source is available (each such case raises a ``[WARN]``).
        """
        if self.dada2_dir is not None:
            ps = self.dada2_dir / "feature_counts_per_sample.csv"
            if ps.exists():
                try:
                    df = pd.read_csv(ps)
                    df["sample"] = df["sample"].astype(str)
                    return df
                except (pd.errors.EmptyDataError, OSError, KeyError) as exc:
                    logger.warning(
                        f"[WARN] feature_counts_per_sample: expected=readable {ps.name}, "
                        f"got=unreadable ({exc}), fallback=seqtab_clean.csv for nonchim only",
                    )
            st = self.dada2_dir / "seqtab_clean.csv"
            if not st.exists():
                logger.warning(
                    f"[WARN] feature_counts_per_sample: expected={ps.name} or seqtab_clean.csv "
                    f"in {self.dada2_dir}, got=neither, fallback=no per-sample ASV counts",
                )
                return None
            logger.warning(
                f"[WARN] feature_counts_per_sample: expected={ps.name}, got=missing (run made "
                f"before it existed), fallback=nonchim ASVs from seqtab_clean.csv, merged NA",
            )
            try:
                tab = pd.read_csv(st, index_col=0)
            except (pd.errors.EmptyDataError, OSError) as exc:
                logger.warning(
                    f"[WARN] feature_counts_per_sample: expected=readable seqtab_clean.csv, "
                    f"got=unreadable ({exc}), fallback=no per-sample ASV counts",
                )
                return None
            n = (tab.apply(pd.to_numeric, errors="coerce").fillna(0) > 0).sum(axis=1)
            return pd.DataFrame({"sample": n.index.astype(str), "nonchim": n.values.astype(int)})
        if self.swarm_otu_table is not None and self.swarm_otu_table.exists():
            try:
                otu = pd.read_csv(self.swarm_otu_table)
            except (pd.errors.EmptyDataError, OSError) as exc:
                logger.warning(
                    f"[WARN] feature_counts_per_sample: expected=readable OTU table, "
                    f"got=unreadable ({self.swarm_otu_table}: {exc}), fallback=no OTU counts",
                )
                return None
            num = otu.apply(pd.to_numeric, errors="coerce")
            meta = {"OTU", "OTU_ID", "total", "cloud", "amplicon", "length", "abundance",
                    "chimera", "spread"}
            cols = [c for c in num.columns if c not in meta and num[c].notna().any()]
            n = (num[cols].fillna(0) > 0).sum(axis=0)
            return pd.DataFrame({"sample": [str(c) for c in n.index],
                                 "clustered": n.values.astype(int)})
        return None

    def write_step_summary(
        self, output_dir: Union[str, Path], summary_df: Optional[pd.DataFrame] = None
    ) -> Path:
        """Write ``step_summary.csv`` (run-level reads + feature counts after each step).

        Args:
            output_dir: Directory to write ``step_summary.csv`` into; created
                (with parents) if it does not exist.
            summary_df: Optional pre-built summary from :meth:`step_summary`.
                When ``None``, :meth:`step_summary` is called to produce it.

        Returns:
            The ``Path`` of the written ``step_summary.csv`` file.
        """
        if summary_df is None:
            summary_df = self.step_summary()
        out_dir = Path(output_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        csv_path = out_dir / "step_summary.csv"
        summary_df.to_csv(csv_path, index=False)
        logger.info(f"Wrote step summary: {csv_path}")
        return csv_path

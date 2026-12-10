"""High-level primer trimming workflows for eDNA metabarcoding.

This module provides orchestration classes for complete trimming workflows:
- StandardTrimmer: Two-pass primer trimming for standard libraries
- LigationTrimmer: Tag demultiplexing + primer detection for ligation-based libraries
"""

import logging
import shutil
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Union

from seednap.steps.trimming.cutadapt_runner import CutadaptRunner, pair_counts
from seednap.steps.trimming.tag_generator import TagFileGenerator
from seednap.steps.trimming.tags_agreement import (
    RENAME_TEMPLATE,
    TagsAgreementChecker,
    TagsAgreementCounts,
    check_tags_agreement,
    write_demux_counts,
)
from seednap.utils.sequences import reverse_complement

logger = logging.getLogger(__name__)


class StandardTrimmer:
    """Two-pass primer trimming workflow for standard (non-ligation) libraries.

    The two-pass approach:
    1. Pass 1: Trim forward/reverse primers from 5' ends (-g/-G)
    2. Pass 2: Trim reverse complement primers from 3' ends (-a/-A)
    """

    def __init__(
        self,
        cores: int = 1,
        error_rate: float = 0.1,
        min_length: int = 20,
        overlap: int = 3,
    ) -> None:
        """
        Initialize standard trimmer.

        Args:
            cores: Number of CPU cores for cutadapt
            error_rate: Maximum allowed error rate (default: 0.1)
            min_length: Minimum read length after trimming (default: 20)
            overlap: Minimum overlap for primer detection (default: 3)
        """
        self.cutadapt = CutadaptRunner(
            cores=cores, error_rate=error_rate, min_length=min_length,
            min_overlap=overlap,
        )

    def trim_sample(
        self,
        r1_input: Union[str, Path],
        r2_input: Union[str, Path],
        output_dir: Union[str, Path],
        sample_name: str,
        forward_primer: str,
        reverse_primer: str,
        keep_untrimmed: bool = False,
        discard_untrimmed: bool = True,
    ) -> Tuple[Path, Path]:
        """
        Perform two-pass primer trimming on a single paired-end sample.

        The two passes remove the amplification primers that flank the target
        barcode: pass 1 strips the forward/reverse primers from the 5' ends, and
        pass 2 strips their reverse complements from the 3' ends (read-through
        when the amplicon is shorter than the read). Pass-1 temp files are always
        cleaned up, even if a pass fails.

        Args:
            r1_input: Input R1 FASTQ file (may be gzipped).
            r2_input: Input R2 FASTQ file (may be gzipped).
            output_dir: Directory for the trimmed output and per-sample logs.
            sample_name: Sample name, used to name output and log files.
            forward_primer: Forward primer sequence (5'->3', IUPAC).
            reverse_primer: Reverse primer sequence (5'->3', IUPAC).
            keep_untrimmed: Route reads lacking the 5' primer to a side file for
                inspection (default: False). When True they are written aside and
                removed from the main output (overrides ``discard_untrimmed``).
            discard_untrimmed: When True (default), pass-1 cutadapt drops reads in
                which the 5' primer was not found (``--discard-untrimmed``). When
                False, such reads are kept in the output. This is the config knob
                ``trimming.discard_untrimmed``; passing it here is what makes it
                take effect (it was previously inert -- untrimmed reads flowed
                through regardless).

        Returns:
            Tuple ``(r1_output_path, r2_output_path)`` of the final trimmed,
            gzipped FASTQ paths (``<output_dir>/<sample_name>.R1.fastq.gz`` and
            ``.R2.fastq.gz``).

        Raises:
            FileNotFoundError: If an input FASTQ file does not exist (from the
                underlying cutadapt call).
            CutadaptError: If either cutadapt pass fails.
        """
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)

        # Per-sample cutadapt logs live in a self-contained logs dir derived from
        # output_dir itself. Walking two levels up from output_dir broke for a
        # shallow standalone -o (e.g. -o /tmp/out walked to mkdir("/logs"),
        # PermissionError). output_dir / "logs" works for both the standalone CLI
        # and the orchestrator (whose output_dir is <output>/01_trim/<marker>).
        log_dir = output_dir / "logs"

        # Calculate reverse complements for 3' trimming
        fwd_rc = reverse_complement(forward_primer)
        rev_rc = reverse_complement(reverse_primer)

        logger.info(f"Starting two-pass trimming for sample: {sample_name}")

        # Every file is gzipped (cutadapt compresses from the .gz extension).
        # Temporary files for pass 1
        r1_temp = output_dir / f"{sample_name}.R1_TEMPORARY.fastq.gz"
        r2_temp = output_dir / f"{sample_name}.R2_TEMPORARY.fastq.gz"

        # Final output files
        r1_final = output_dir / f"{sample_name}.R1.fastq.gz"
        r2_final = output_dir / f"{sample_name}.R2.fastq.gz"

        # Untrimmed files (if keeping)
        untrimmed_r1 = output_dir / f"untrimmed_{sample_name}.R1.fastq.gz" if keep_untrimmed else None
        untrimmed_r2 = output_dir / f"untrimmed_{sample_name}.R2.fastq.gz" if keep_untrimmed else None

        # Pass 1: Trim 5' primers (-g/-G). Reads without the 5' primer are routed to a
        # side file when keep_untrimmed, else discarded when discard_untrimmed, else kept.
        do_discard = discard_untrimmed and not keep_untrimmed
        if not keep_untrimmed and not discard_untrimmed:
            logger.warning(
                f"[WARN] trimming {sample_name}: expected=primer on every read, "
                f"got=discard_untrimmed=False, fallback=reads lacking the 5' primer are "
                f"KEPT in the trimmed output"
            )
        logger.info(f"Pass 1: Trimming 5' primers for {sample_name}")
        try:
            self.cutadapt.trim_primers(
                r1_input=r1_input,
                r1_output=r1_temp,
                r2_input=r2_input,
                r2_output=r2_temp,
                forward_primer=forward_primer,
                reverse_primer=reverse_primer,
                untrimmed_r1=untrimmed_r1,
                untrimmed_r2=untrimmed_r2,
                discard_untrimmed=do_discard,
                log_file=log_dir / f"{sample_name}_trim_pass1.txt",
            )

            # Pass 2: Trim 3' primers (-a/-A) on reverse complements
            logger.info(f"Pass 2: Trimming 3' primers for {sample_name}")
            self.cutadapt.trim_primers(
                r1_input=r1_temp,
                r1_output=r1_final,
                r2_input=r2_temp,
                r2_output=r2_final,
                adapter_3p_r1=rev_rc,
                adapter_3p_r2=fwd_rc,
                log_file=log_dir / f"{sample_name}_trim_pass2.txt",
            )
        finally:
            # Always remove the pass-1 temp files, even if a pass raised, so an
            # aborted run does not leave misleading orphan *_TEMPORARY.fastq.gz files.
            for temp in (r1_temp, r2_temp):
                if temp.exists():
                    temp.unlink()

        if not keep_untrimmed and untrimmed_r1 and untrimmed_r2:
            if untrimmed_r1.exists():
                untrimmed_r1.unlink()
            if untrimmed_r2.exists():
                untrimmed_r2.unlink()

        logger.info(f"Completed two-pass trimming for {sample_name}")
        return (r1_final, r2_final)

    def trim_directory(
        self,
        raw_reads_dir: Union[str, Path],
        output_dir: Union[str, Path],
        forward_primer: str,
        reverse_primer: str,
        keep_untrimmed: bool = False,
        discard_untrimmed: bool = True,
    ) -> List[Tuple[Path, Path]]:
        """
        Trim all paired-end samples found in a directory.

        Globs for ``*_R1.fastq.gz`` (then ``*_R1.fastq``) files, pairs each with
        its matching ``_R2`` mate, and runs two-pass primer trimming on each.
        Samples whose R2 mate is missing are skipped with a warning rather than
        aborting the batch.

        Args:
            raw_reads_dir: Directory containing raw paired-end FASTQ files.
            output_dir: Output directory for trimmed reads.
            forward_primer: Forward primer sequence (5'->3', IUPAC).
            reverse_primer: Reverse primer sequence (5'->3', IUPAC).
            keep_untrimmed: Save untrimmed reads to side files (default: False).
            discard_untrimmed: When True (default), pass-1 cutadapt drops reads in
                which the 5' primer was not found; when False they are kept. Passed
                through to trim_sample for each sample. See trim_sample for details.

        Returns:
            List of ``(r1_output, r2_output)`` path tuples, one per successfully
            trimmed sample. Empty if no R1 FASTQ files were found.

        Raises:
            FileNotFoundError: If ``raw_reads_dir`` does not exist.
            CutadaptError: If a cutadapt pass fails for a sample.
        """
        raw_reads_dir = Path(raw_reads_dir)
        if not raw_reads_dir.exists():
            raise FileNotFoundError(f"Raw reads directory not found: {raw_reads_dir}")

        # Find all R1 files
        r1_files = sorted(raw_reads_dir.glob("*_R1.fastq.gz"))
        if not r1_files:
            r1_files = sorted(raw_reads_dir.glob("*_R1.fastq"))

        if not r1_files:
            logger.warning(f"No R1 FASTQ files found in {raw_reads_dir}")
            return []

        logger.info(f"Found {len(r1_files)} samples to trim")

        results = []
        for r1_file in r1_files:
            # Get sample name and corresponding R2 file
            sample_name = r1_file.name.replace("_R1.fastq.gz", "").replace("_R1.fastq", "")

            # Find R2 file
            r2_pattern = f"{sample_name}_R2.fastq*"
            r2_files = list(raw_reads_dir.glob(r2_pattern))

            if not r2_files:
                logger.warning(f"No R2 file found for {sample_name}, skipping")
                continue

            r2_file = r2_files[0]

            # Trim sample
            result = self.trim_sample(  # discard_untrimmed threaded below
                r1_input=r1_file,
                r2_input=r2_file,
                output_dir=output_dir,
                sample_name=sample_name,
                forward_primer=forward_primer,
                reverse_primer=reverse_primer,
                keep_untrimmed=keep_untrimmed,
                discard_untrimmed=discard_untrimmed,
            )
            results.append(result)

        logger.info(f"Completed trimming {len(results)} samples")
        return results


class LigationTrimmer:
    """Complete workflow for ligation-based library demultiplexing and trimming.

    The ligation demultiplexing workflow, per library:
    1. Demultiplex the library by tags (tag files are generated once, beforehand,
       with :meth:`generate_tag_files`); the sample is chosen by the R1 tag
    2. Per sample (optional, ``tags_agreement``): drop the pairs whose other tags
       (R2 tag, or a tag at the read-through end) name a different sample
    3. Per sample: detect primers in the expected orientation (round 1)
    4. Per sample: detect primers in the reverse orientation (round 2)
    5. Per sample: merge both rounds into realigned, gzipped R1/R2 FASTQs

    Intermediate files are deleted as soon as they are consumed: a sample's
    demultiplexed and primer-detection FASTQs are removed right after its merged
    output is written, and the library's work directory is removed at the end
    (also on failure). Only the per-sample outputs, the cutadapt logs and the
    per-sample ``<sample>_demux_counts.tsv`` remain.
    """

    def __init__(
        self,
        cores: int = 1,
        error_rate: float = 0.1,
        min_length: int = 20,
        min_tag_overlap: int = 8,
        tags_agreement: bool = True,
    ) -> None:
        """
        Initialize ligation trimmer.

        Args:
            cores: Number of CPU cores for cutadapt
            error_rate: Maximum allowed error rate for primer detection
            min_length: Minimum read length
            min_tag_overlap: Minimum overlap for tag matching (default: 8)
            tags_agreement: Check that the tags found on both ends of a pair name
                the same sample, and drop the pairs where they do not (default:
                True). A pair with no tag found besides the R1 tag is kept. False
                reproduces the legacy behaviour (sample chosen by R1 only).
        """
        self.cutadapt = CutadaptRunner(
            cores=cores,
            error_rate=error_rate,
            min_length=min_length,
            no_indels=True,  # For tag matching
        )
        self.tag_generator = TagFileGenerator(min_overlap=min_tag_overlap)
        self.cores = cores
        self.tags_agreement = tags_agreement

    def generate_tag_files(
        self,
        metadata_csv: Union[str, Path],
        output_dir: Union[str, Path],
        libraries: Optional[List[str]] = None,
        primer_forward: Optional[str] = None,
    ) -> Dict[str, Path]:
        """Write one cutadapt tag FASTA per library, once for the whole run.

        Args:
            metadata_csv: Metadata CSV with eventID, tag_demultiplex and library columns.
            output_dir: Directory for the tag files (``<library>.fasta``).
            libraries: Restrict to these libraries (default: every library in the CSV).
            primer_forward: Restrict to rows of this marker (``pcr_primer_forward``),
                when the CSV has that column.

        Returns:
            Mapping of library name to its tag FASTA.
        """
        return self.tag_generator.generate_ligation_tag_files(
            metadata_csv=metadata_csv,
            output_dir=output_dir,
            libraries=libraries,
            primer_forward=primer_forward,
        )

    @staticmethod
    def library_tag_file(
        tag_files: Dict[str, Path], library_name: str, metadata_csv: Union[str, Path]
    ) -> Path:
        """Return the tag FASTA of ``library_name``, or raise a descriptive error.

        Args:
            tag_files: Mapping returned by :meth:`generate_tag_files`.
            library_name: Library to look up.
            metadata_csv: Metadata CSV the tag files came from (for the error message).

        Returns:
            Path to the library's tag FASTA.

        Raises:
            ValueError: If the library has no tag file.
        """
        if library_name not in tag_files:
            raise ValueError(
                f"Library '{library_name}' was not found in the 'library' column of "
                f"the metadata CSV ({metadata_csv}). Tag files were generated per "
                f"library from that column; the libraries found were: "
                f"{sorted(tag_files)}. The match is exact and case-sensitive. For "
                f"the standalone 'demultiplex' command, make the LIBRARY_NAME argument "
                f"equal to one of the library values listed above."
            )
        return tag_files[library_name]

    def process_library(
        self,
        raw_reads_dir: Union[str, Path],
        library_name: str,
        tag_file: Union[str, Path],
        output_dir: Union[str, Path],
        work_dir: Union[str, Path],
        log_dir: Union[str, Path],
        forward_primer: str,
        reverse_primer: str,
        max_sample_failure_rate: float = 0.5,
    ) -> List[str]:
        """
        Demultiplex one ligation library into per-sample, primer-oriented FASTQs.

        Per-sample errors (cutadapt failure, etc.) are collected and logged; the
        library aborts only if more than `max_sample_failure_rate` of samples
        fail. This prevents one bad sample from killing an entire 200-sample
        library.

        Outputs are ``<output_dir>/<sample>.R1.fastq.gz`` / ``.R2.fastq.gz``.
        The cutadapt reports are kept in ``log_dir`` for read tracking:
        ``<library>_demultiplex.txt`` (tag assignment of the whole library) and
        ``<sample>_primer_round1.txt`` / ``_primer_round2.txt`` (reads entering
        primer detection = reads assigned to the sample, and reads kept in each
        orientation), plus ``<sample>_demux_counts.tsv`` (library, tag-assigned
        pairs, tags agreement counts, pairs kept in each orientation). Everything
        under ``work_dir`` is temporary and is deleted
        before this method returns, including on failure.

        Args:
            raw_reads_dir: Directory with raw library FASTQ files
            library_name: Library identifier (matches filename prefix)
            tag_file: This library's tag FASTA (from :meth:`generate_tag_files`)
            output_dir: Directory receiving the per-sample FASTQs
            work_dir: Scratch directory for this library's intermediate files
            log_dir: Directory for the kept cutadapt reports
            forward_primer: Forward primer sequence
            reverse_primer: Reverse primer sequence
            max_sample_failure_rate: Abort if more than this fraction of samples
                fail. Default 0.5 (50%). Set to 1.0 to never abort.

        Returns:
            Names of the samples written to ``output_dir``.

        Raises:
            FileNotFoundError: If input files not found
            ValueError: If too many samples fail
        """
        logger.info(f"Processing ligation library: {library_name}")

        raw_reads_dir = Path(raw_reads_dir)
        output_dir = Path(output_dir)
        work_dir = Path(work_dir)
        log_dir = Path(log_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
        log_dir.mkdir(parents=True, exist_ok=True)

        # Find library FASTQ files
        r1_matches = list(raw_reads_dir.glob(f"{library_name}*_R1.fastq.gz"))
        r2_matches = list(raw_reads_dir.glob(f"{library_name}*_R2.fastq.gz"))

        if not r1_matches or not r2_matches:
            raise FileNotFoundError(
                f"No FASTQ files found for library '{library_name}' in {raw_reads_dir}. "
                f"The ligation demultiplex step globs for "
                f"'{library_name}*_R1.fastq.gz' and '{library_name}*_R2.fastq.gz'; "
                f"nothing matched. Either the prefix is wrong (the LIBRARY_NAME CLI "
                f"argument, or the 'library' values of metadata.demultiplexing, which the "
                f"pipeline uses as the library-file prefix), or the raw files use a "
                f"different naming scheme. The suffix must be exactly '_R1.fastq.gz' / "
                f"'_R2.fastq.gz' (underscore, not '.R1' / '.R2'). List {raw_reads_dir} "
                f"and confirm at least one file begins with '{library_name}' and ends in "
                f"'_R1.fastq.gz' (and its matching '_R2.fastq.gz')."
            )

        r1_file = r1_matches[0]
        r2_file = r2_matches[0]

        try:
            return self._process_library(
                r1_file, r2_file, library_name, Path(tag_file), output_dir, work_dir,
                log_dir, forward_primer, reverse_primer, max_sample_failure_rate,
            )
        finally:
            # Intermediates are never kept, not even after a failure: the cutadapt
            # reports in log_dir are the record, and a re-run starts from scratch.
            shutil.rmtree(work_dir, ignore_errors=True)

    def _process_library(
        self,
        r1_file: Path,
        r2_file: Path,
        library_name: str,
        tag_file: Path,
        output_dir: Path,
        work_dir: Path,
        log_dir: Path,
        forward_primer: str,
        reverse_primer: str,
        max_sample_failure_rate: float,
    ) -> List[str]:
        """Body of :meth:`process_library` (which owns the work-dir cleanup).

        Args:
            r1_file: The library's raw R1 FASTQ.
            r2_file: The library's raw R2 FASTQ.
            library_name: Library identifier.
            tag_file: This library's tag FASTA.
            output_dir: Directory receiving the per-sample FASTQs.
            work_dir: Scratch directory for this library's intermediate files.
            log_dir: Directory for the kept cutadapt reports.
            forward_primer: Forward primer sequence.
            reverse_primer: Reverse primer sequence.
            max_sample_failure_rate: Abort threshold on the fraction of failed samples.

        Returns:
            Names of the samples written to ``output_dir``.

        Raises:
            ValueError: If too many samples fail.
        """
        # Step 1: Demultiplex by tags
        logger.info("Step 1: Demultiplexing by tags")
        demux_dir = work_dir / "demultiplex"
        demux_log = log_dir / f"{library_name}_demultiplex.txt"
        demux_log.unlink(missing_ok=True)  # cutadapt reports are appended
        report = self.cutadapt.demultiplex_by_tags(
            r1_input=r1_file,
            r2_input=r2_file,
            tag_file=tag_file,
            output_dir=demux_dir,
            discard_untrimmed=True,
            log_file=demux_log,
            # Record the tag matched on each mate for the tags agreement check.
            rename_template=RENAME_TEMPLATE if self.tags_agreement else None,
        )
        total, assigned = pair_counts(report)
        if total and assigned is not None:
            logger.info(
                f"Library {library_name}: {assigned:,} of {total:,} read pairs "
                f"({100 * assigned / total:.1f}%) matched a sample tag"
            )

        # Get list of demultiplexed samples. cutadapt names each per-tag output
        # file after the matched adapter (the {name} placeholder = the sample
        # name from the tag FASTA) and writes a single catch-all bucket named
        # exactly 'unknown.R*.fastq.gz' for reads matching no tag. Exclude only
        # that exact catch-all name; a substring test would silently drop
        # legitimate samples whose eventID contains 'unknown' (e.g. an
        # undetermined-site blank). With --discard-untrimmed cutadapt does not
        # even emit the catch-all, so normally nothing is excluded here.
        all_names = sorted(
            {
                f.name.replace(".R1.fastq.gz", "").replace(".R2.fastq.gz", "")
                for f in demux_dir.glob("*.R*.fastq.gz")
            }
        )
        samples = [name for name in all_names if name.lower() != "unknown"]
        excluded = [name for name in all_names if name.lower() == "unknown"]
        if excluded:
            logger.warning(
                f"[WARN] demultiplex {library_name}: expected=per-sample tag "
                f"outputs only, got=catch-all bucket(s) {excluded}, "
                f"fallback=excluded from the sample list (reads matching no tag)"
            )

        logger.info(f"Demultiplexed {len(samples)} samples")

        # Calculate primer patterns for detection
        fwd_rc = reverse_complement(forward_primer)
        rev_rc = reverse_complement(reverse_primer)

        # Round 1, expected orientation: R1 carries the forward primer.
        # Round 2, reverse orientation: R1 carries the reverse primer.
        rounds = {
            1: (f"^{forward_primer}...{rev_rc}", f"^{reverse_primer}...{fwd_rc}"),
            2: (f"^{reverse_primer}...{fwd_rc}", f"^{forward_primer}...{rev_rc}"),
        }

        # Steps 2-5, one sample at a time so each sample's intermediates are
        # deleted as soon as its merged output exists.
        checker: Optional[TagsAgreementChecker] = None
        if self.tags_agreement:
            checker = TagsAgreementChecker(
                TagFileGenerator.read_tag_fasta(tag_file), forward_primer, reverse_primer
            )
            logger.info("Steps 2-5: Checking tags agreement, detecting primers (both "
                        "orientations) and realigning reads")
        else:
            logger.info("Steps 3-5: Detecting primers (both orientations) and realigning "
                        "reads (tags agreement check disabled)")
        primer_detect_dir = work_dir / "primer_detection"
        primer_detect_dir.mkdir(parents=True, exist_ok=True)
        agreement_dir = work_dir / "tags_agreement"
        if checker is not None:
            agreement_dir.mkdir(parents=True, exist_ok=True)

        # Track per-sample failures so one bad sample doesn't kill the library.
        failed_samples: List[str] = []
        empty_samples: List[str] = []
        written: List[str] = []
        lib_totals = TagsAgreementCounts()
        for sample in samples:
            demux_r1 = demux_dir / f"{sample}.R1.fastq.gz"
            demux_r2 = demux_dir / f"{sample}.R2.fastq.gz"
            agreed_r1 = agreement_dir / f"{sample}.R1.fastq.gz"
            agreed_r2 = agreement_dir / f"{sample}.R2.fastq.gz"
            detected = {
                (n, read): primer_detect_dir / f"trim_round{n}_{sample}.{read}.fastq.gz"
                for n in rounds
                for read in ("R1", "R2")
            }
            try:
                counts_row: Dict[str, object] = {
                    "sample": sample, "library": library_name,
                    "tags_checked": checker is not None,
                }
                if checker is not None:
                    agreement = check_tags_agreement(
                        demux_r1, demux_r2, agreed_r1, agreed_r2, sample, checker
                    )
                    lib_totals += agreement
                    counts_row.update(
                        tag_assigned=agreement.pairs_in, agree=agreement.agree,
                        r1_only=agreement.r1_only, disagree=agreement.disagree,
                        tags_agreed=agreement.kept,
                    )
                    primer_in_r1, primer_in_r2 = agreed_r1, agreed_r2
                else:
                    primer_in_r1, primer_in_r2 = demux_r1, demux_r2

                kept = 0
                for n, (pattern_r1, pattern_r2) in rounds.items():
                    round_log = log_dir / f"{sample}_primer_round{n}.txt"
                    round_log.unlink(missing_ok=True)
                    report = self.cutadapt.detect_primers_no_trim(
                        r1_input=primer_in_r1,
                        r1_output=detected[(n, "R1")],
                        r2_input=primer_in_r2,
                        r2_output=detected[(n, "R2")],
                        adapter_5p_r1=pattern_r1,
                        adapter_5p_r2=pattern_r2,
                        discard_untrimmed=True,
                        log_file=round_log,
                    )
                    processed, n_written = pair_counts(report)
                    kept += n_written or 0
                    counts_row["orient_fwd" if n == 1 else "orient_rev"] = n_written
                    if n == 1 and checker is None:
                        counts_row["tag_assigned"] = processed
                write_demux_counts(log_dir / f"{sample}_demux_counts.tsv", counts_row)

                # Reads can be sequenced in either orientation. To make the final
                # output consistent (final R1 always = forward-strand read, final
                # R2 always = reverse-strand read), round 2's mates are swapped:
                # round2.R2 (the forward-primer read in opposite-orientation pairs)
                # joins the final R1, and round2.R1 joins the final R2.
                self._concat_files(
                    [detected[(1, "R1")], detected[(2, "R2")]],
                    output_dir / f"{sample}.R1.fastq.gz",
                )
                self._concat_files(
                    [detected[(1, "R2")], detected[(2, "R1")]],
                    output_dir / f"{sample}.R2.fastq.gz",
                )
                written.append(sample)
                if kept == 0:
                    empty_samples.append(sample)
            except Exception as e:
                logger.warning(
                    f"Primer detection / realignment failed for sample '{sample}': {e}"
                )
                failed_samples.append(sample)
            finally:
                for f in (demux_r1, demux_r2, agreed_r1, agreed_r2, *detected.values()):
                    f.unlink(missing_ok=True)

        if checker is not None and lib_totals.pairs_in:
            logger.info(
                f"Tags agreement {library_name}: {lib_totals.disagree:,} of "
                f"{lib_totals.pairs_in:,} tag-assigned pairs "
                f"({100 * lib_totals.disagree / lib_totals.pairs_in:.1f}%) discarded "
                f"(another tag names a different sample); kept {lib_totals.agree:,} "
                f"with both ends agreeing and {lib_totals.r1_only:,} with the R1 tag only"
            )

        # Samples whose merged output carries no surviving reads are written as
        # valid but empty per-sample FASTQs; name them in a [WARN] rather than
        # letting an empty file pass silently as a real sample.
        if empty_samples:
            logger.warning(
                f"[WARN] realign {library_name}: expected=at least one surviving "
                f"read per sample, got=zero reads after primer detection for "
                f"sample(s) {empty_samples}, fallback=empty per-sample FASTQ(s) "
                f"written (these samples contribute nothing downstream)"
            )

        if samples and (len(failed_samples) / len(samples)) > max_sample_failure_rate:
            raise ValueError(
                f"Demultiplexing failed for {len(failed_samples)} of "
                f"{len(samples)} samples ({100 * len(failed_samples) / len(samples):.0f}%) "
                f"in library '{library_name}', exceeding the "
                f"max_sample_failure_rate of {max_sample_failure_rate:.0%}. "
                f"Failed samples (first 10): {failed_samples[:10]}"
            )

        if failed_samples:
            logger.warning(
                f"Demultiplex completed with {len(failed_samples)} failed sample(s) "
                f"out of {len(samples)} for library '{library_name}': "
                f"{failed_samples[:10]}"
                f"{'...' if len(failed_samples) > 10 else ''}"
            )

        logger.info(f"Completed ligation library processing: {library_name}")
        return written

    @staticmethod
    def _concat_files(input_files: List[Path], output_file: Path) -> None:
        """
        Concatenate gzipped files byte-for-byte into one gzipped file.

        A concatenation of gzip streams is itself a valid gzip file (a
        multi-member stream, read transparently by cutadapt, zlib and Python's
        gzip), so no decompression or re-compression is needed.

        Args:
            input_files: Gzipped input files; missing ones are skipped
            output_file: Gzipped output file
        """
        with open(output_file, "wb") as f_out:
            for input_file in input_files:
                if input_file.exists():
                    with open(input_file, "rb") as f_in:
                        shutil.copyfileobj(f_in, f_out)

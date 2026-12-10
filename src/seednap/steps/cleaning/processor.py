"""Control decontamination of an abundance table against its negative controls (blanks).

Which blank cleans which sample is set by a **batch column** of the per-sample sheet
(``cleaning.batch_by``, default ``extraction_batch_id``):

* a blank with a batch value cleans the samples with the same value;
* a blank with no batch value cleans every sample;
* a sample with no batch value is cleaned by every blank (``[WARN]``);
* with no batch column at all (``batch_by: all``, or the column is missing from the sheet)
  every blank cleans every sample.

For each OTU/ASV with reads in an applicable blank, the sample's count is cleaned by
``method``: ``subtract`` removes the blank's read count (the largest one when several
blanks apply), never going below 0; ``remove_all`` sets it to 0. Then every sample count
still below ``min_reads`` (``cleaning.min_reads``) is set to 0, whether or
not a blank touched it. The cleaned table keeps the blanks' own columns unchanged and adds an
``in_negative_control`` OTU flag. Whether the export keeps the original counts next to the
cleaned ones is decided at export (``cleaning.mode``), not here.

Control identity comes from the manifest (``samp_category`` from the sheet, else the sample
name); a column absent from the manifest is classified by name and warned about. Positive
controls are never used as blanks. No silent fallbacks: zero blanks, a blank whose batch
matches no sample, samples without a batch and orphan columns all emit ``[WARN]``, and every
removed read is counted in the per-sample report.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pandas as pd
from pydantic import BaseModel, ConfigDict, Field

from seednap.config.manifest import _ABUNDANCE_META_COLUMNS, SampleManifest, classify_control
from seednap.utils.taxonomy import TAXONOMIC_RANKS

logger = logging.getLogger(__name__)

CLEANING_METHODS = ("subtract", "remove_all")
# batch_by value meaning "no batches: every blank cleans every sample".
NO_BATCHES = "all"
# OTU-level flag column added to the output marking OTUs seen in any negative control.
CONTROL_FLAG_COL = "in_negative_control"

# Per-OTU annotation/metadata columns that are NOT biological samples. A taxonomy
# or BLAST table interleaves these with the numeric sample columns; some (pident,
# the boolean is_contaminant_candidate) are numeric and would otherwise be mistaken
# for samples. This mirrors the sample-detection set used by
# long_formatter._transform_to_long_format and utils.taxonomy (a sample column is
# numeric and not in this known non-sample set). The rank list comes from the
# single source of truth (TAXONOMIC_RANKS) so the schema cannot drift.
_NON_SAMPLE_COLUMNS = frozenset(TAXONOMIC_RANKS) | {
    "sequence", "Sequence", "ASV_ID", "OTU", "OTU_ID", "taxon", "rank",
    "pident", "is_contaminant_candidate", CONTROL_FLAG_COL,
}
# Numeric per-OTU columns of an ecotag table (also dropped by the long formatter).
_NON_SAMPLE_EXACT_LOWER = _ABUNDANCE_META_COLUMNS | {"x", "count", "definition", "scientific_name"}
_NON_SAMPLE_PATTERNS = ("best_identity", "best_match", "match_count", "species_list", "taxid")


def _is_sample_column(df: pd.DataFrame, col: str, id_col: str) -> bool:
    """Return True if ``col`` of a taxonomy/abundance table holds one sample's read counts.

    A sample column is numeric and is not the OTU id, a taxonomy rank, or a per-OTU
    annotation (``pident``, ``is_contaminant_candidate``, ecotag's ``count``/``taxid``/
    ``best_identity...``, a ``total`` column ...).

    Args:
        df: The table.
        col: The column name.
        id_col: The OTU identifier column.

    Returns:
        True for a sample (or control) column.
    """
    name = str(col)
    low = name.lower()
    return (
        col != id_col
        and name not in _NON_SAMPLE_COLUMNS
        and low not in _NON_SAMPLE_EXACT_LOWER
        and not any(p in low for p in _NON_SAMPLE_PATTERNS)
        and pd.api.types.is_numeric_dtype(df[col])
    )


class CleaningResult(BaseModel):
    """Summary of a cleaning run (the per-sample table is returned alongside, as a DataFrame)."""

    model_config = ConfigDict(extra="forbid")

    method: str
    batched: bool = Field(description="Blanks were matched to samples by a batch column")
    n_controls: int = Field(description="Negative-control columns found in the abundance table")
    n_samples: int = Field(description="Biological sample columns cleaned")
    n_otus_flagged: int = Field(description="OTUs present in at least one negative control")
    min_reads: int = Field(description="Sample counts below this were set to 0")
    total_reads_removed: int = Field(
        description="Reads removed across all samples (blanks + min_reads)"
    )
    reads_removed_below_min: int = Field(
        description="Of total_reads_removed, reads removed by min_reads"
    )


def read_batch_column(samples_csv: Path, column: str) -> Optional[Dict[str, Optional[str]]]:
    """Read ``eventID -> batch`` from the ``column`` of a per-sample sheet.

    The sample column is found as for the manifest (``material_sample_id``, else
    ``eventID``/``samp_name``; any casing, BOM tolerated); ``column`` is matched
    case-insensitively. Empty or missing-value cells (``NA``, ``nan`` ...) give None.

    Args:
        samples_csv: The per-sample CSV (``metadata.samples``).
        column: The batch column name (``cleaning.batch_by``), or ``"all"``.

    Returns:
        The mapping, or None when ``column`` is ``"all"`` or absent from the sheet (a
        ``[WARN]`` is logged when absent).

    Raises:
        ValueError: The sheet has no material_sample_id (or eventID/samp_name) column.
    """
    from seednap.config.manifest_migrate import _build_header_map, _cell

    samples_csv = Path(samples_csv)
    if column.strip().lower() == NO_BATCHES:
        logger.info("cleaning: batch_by='all', every blank cleans every sample")
        return None
    df = pd.read_csv(samples_csv, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    ev_col = _build_header_map(list(df.columns))[0].get("eventID")
    if ev_col is None:
        raise ValueError(f"{samples_csv} has no material_sample_id (or eventID/samp_name) column")
    by_lower = {str(c).strip().lower(): c for c in df.columns}
    batch_col = by_lower.get(column.strip().lower())
    if batch_col is None:
        logger.warning(
            f"[WARN] cleaning: expected=a {column!r} batch column in {samples_csv.name}, "
            f"got=none, fallback=every blank cleans every sample (set cleaning.batch_by to "
            f"the column that groups samples with their blanks, or to 'all' to silence this)"
        )
        return None
    batches: Dict[str, Optional[str]] = {}
    for ev_raw, b_raw in zip(df[ev_col], df[batch_col]):
        ev, b = _cell(ev_raw), _cell(b_raw)
        if not ev:
            continue
        if ev in batches and batches[ev] != b:
            logger.warning(
                f"[WARN] cleaning: {ev!r} has two {column!r} values ({batches[ev]!r}, {b!r}) "
                f"in {samples_csv.name}, fallback=using {batches[ev]!r}"
            )
            continue
        batches[ev] = b
    return batches


class CleaningProcessor:
    """Clean an abundance (OTU/ASV x sample) table against its negative controls.

    See the module docstring for which blank cleans which sample, what each ``method``
    does and how ``min_reads`` applies.
    """

    def __init__(self, method: str = "subtract", min_reads: int = 0) -> None:
        """Initialize the cleaning processor.

        Args:
            method: ``subtract`` (remove the blank's read count, the largest one when
                several blanks apply, never below 0) or ``remove_all`` (set the OTU to 0
                in the sample).
            min_reads: After the blanks, a sample count below this is set to 0.
                0 (the default) keeps every count.

        Raises:
            ValueError: If ``method`` is not one of :data:`CLEANING_METHODS`, or
                ``min_reads`` is negative.
        """
        if method not in CLEANING_METHODS:
            raise ValueError(f"method must be one of {CLEANING_METHODS}; got {method!r}")
        if min_reads < 0:
            raise ValueError(f"min_reads must be >= 0; got {min_reads}")
        self.method = method
        self.min_reads = int(min_reads)

    def clean(
        self,
        abundance: pd.DataFrame,
        manifest: Optional[SampleManifest],
        *,
        id_col: str,
        sample_cols: Optional[List[str]] = None,
        batches: Optional[Dict[str, Optional[str]]] = None,
    ) -> Tuple[pd.DataFrame, pd.DataFrame, CleaningResult]:
        """Clean ``abundance`` (one row per OTU, numeric sample columns) using ``manifest``.

        Args:
            abundance: OTU x sample table; ``id_col`` is the OTU identifier column.
            manifest: Gives each sample's ``samp_category`` (which columns are blanks).
                None when there is no sample sheet: every column is classified by its
                name (one ``[WARN]`` lists the blanks found).
            id_col: Name of the OTU identifier column (e.g. "sequence" or "ASV_ID").
            sample_cols: Explicit sample columns. When omitted, see
                :func:`_is_sample_column` (numeric, not an id/taxonomy/annotation column).
            batches: ``eventID -> batch`` (see :func:`read_batch_column`); None means no
                batches: every blank cleans every sample.

        Returns:
            A tuple ``(cleaned_df, report_df, result)``:

            * ``cleaned_df``: a copy of ``abundance`` with the samples' counts cleaned
              (blanks, then counts below ``min_reads`` set to 0) and
              a boolean ``in_negative_control`` column (the OTU has reads in any blank).
              The blanks' own columns are unchanged.
            * ``report_df``: one row per biological sample: ``eventID``, ``batch``,
              ``reads_before``, ``reads_after``, ``n_reads_removed`` (total),
              ``n_reads_below_min`` (of those, removed by ``min_reads``),
              ``n_otus_reduced``
              (OTUs whose count went down), ``n_otus_removed`` (OTUs that went to 0),
              ``n_otus_before`` / ``n_otus_after_blanks`` / ``n_otus_after`` (OTUs with
              reads before cleaning, after the blanks, and after ``min_reads``) and
              ``driving_controls`` ("|"-joined blanks applied to the sample).
            * ``result``: run-level counts.

        Raises:
            ValueError: If ``id_col`` is not a column of ``abundance``.
        """
        if id_col not in abundance.columns:
            raise ValueError(f"id_col {id_col!r} not in abundance columns")

        df = abundance.copy()
        have_sheet = manifest is not None
        by_event = {r.eventID: r for r in manifest.rows} if manifest is not None else {}

        if sample_cols is None:
            sample_cols = [c for c in df.columns if _is_sample_column(df, c, id_col)]
        else:
            sample_cols = [c for c in sample_cols if c in df.columns and c != id_col]

        control_cols: List[str] = []
        bio_cols: List[str] = []
        for c in sample_cols:
            row = by_event.get(c)
            if row is not None and row.samp_category == "negative control":
                control_cols.append(c)
            elif row is not None and row.is_control:
                # A positive control / PCR standard deliberately contains target species; using
                # it for decontamination would erase legitimate reads. Exclude it, but record it.
                bio_cols.append(c)
                logger.warning(
                    f"[WARN] cleaning: expected=negative control for decontamination, "
                    f"got={c!r} is samp_category={row.samp_category!r} (not a negative control), "
                    f"fallback=not used as a decontamination control"
                )
            elif row is not None:
                bio_cols.append(c)
            else:
                cls = classify_control(c)
                if cls.neg_cont_type is not None and cls.samp_category == "negative control":
                    control_cols.append(c)
                    if have_sheet:
                        logger.warning(
                            f"[WARN] cleaning: expected control {c!r} in the sample sheet, "
                            f"got=absent, fallback=classified by name as {cls.neg_cont_type!r}"
                        )
                elif cls.is_control:
                    bio_cols.append(c)
                    logger.warning(
                        f"[WARN] cleaning: column {c!r} is absent from the sample sheet and "
                        f"classifies as samp_category={cls.samp_category!r} (not a negative "
                        f"control), fallback=not used as a decontamination control"
                    )
                elif cls.warn_reason:
                    bio_cols.append(c)
                    logger.warning(
                        f"[WARN] cleaning: column {c!r} is absent from the sample sheet; "
                        f"treated as a biological sample. {cls.warn_reason}"
                    )
                else:
                    bio_cols.append(c)
                    if have_sheet:
                        logger.warning(
                            f"[WARN] cleaning: sample column {c!r} is absent from the sample "
                            f"sheet; treated as a biological sample"
                        )

        if not have_sheet:
            logger.warning(
                f"[WARN] cleaning: expected=a sample sheet (metadata.samples), got=none, "
                f"fallback=negative controls detected by name ({len(control_cols)} found: "
                f"{control_cols}) and every blank cleans every sample"
            )
        if not control_cols:
            logger.warning(
                "[WARN] cleaning: expected=at least one negative control column, got=none, "
                "fallback=no cleaning performed (contamination cannot be assessed)"
            )

        batched = batches is not None
        batch_of: Dict[str, Optional[str]] = dict(batches or {})

        # A blank with a batch value cleans that batch; one without cleans every sample.
        scoped: Dict[str, str] = {c: str(batch_of[c]) for c in control_cols if batch_of.get(c)}
        global_controls = [c for c in control_cols if c not in scoped]
        if batched and global_controls:
            logger.info(
                f"cleaning: {len(global_controls)} blank(s) have no batch value and clean every "
                f"sample: {global_controls}"
            )
        sample_batches = {batch_of.get(c) for c in bio_cols} - {None}
        for c, b in scoped.items():
            if b not in sample_batches:
                logger.warning(
                    f"[WARN] cleaning: blank {c!r} batch={b!r} matches no biological sample; "
                    f"it cleans nothing"
                )
        unbatched = [c for c in bio_cols if not batch_of.get(c)]
        if batched and unbatched:
            logger.warning(
                f"[WARN] cleaning: expected=a batch value for every sample, got={len(unbatched)} "
                f"sample(s) without one, fallback=cleaned by every blank: {unbatched}"
            )

        # OTU-level flag: present in ANY blank (computed before cleaning).
        if control_cols:
            df[CONTROL_FLAG_COL] = (df[control_cols] > 0).any(axis=1)
        else:
            df[CONTROL_FLAG_COL] = False
        n_otus_flagged = int(df[CONTROL_FLAG_COL].sum())

        report_rows: List[Dict[str, object]] = []
        total_removed = 0
        total_below = 0
        for s in bio_cols:
            sb = batch_of.get(s)
            if sb:
                applicable = global_controls + [c for c, b in scoped.items() if b == sb]
            else:
                applicable = list(control_cols)
            before = df[s]
            if applicable:
                if self.method == "subtract":
                    after = (before - df[applicable].max(axis=1)).clip(lower=0)
                else:
                    after = before.where(~(df[applicable] > 0).any(axis=1), 0)
                after = after.astype(before.dtype)
            else:
                after = before
            n_otus_after_blanks = int((after > 0).sum())
            below = (after > 0) & (after < self.min_reads)
            n_below = int(after[below].sum())
            after = after.where(~below, 0)
            reduced = after < before
            n_reads = int((before - after).sum())
            report_rows.append({
                "eventID": s,
                "batch": sb,
                "reads_before": int(before.sum()),
                "reads_after": int(after.sum()),
                "n_reads_removed": n_reads,
                "n_reads_below_min": n_below,
                "n_otus_reduced": int(reduced.sum()),
                "n_otus_removed": int((reduced & (after == 0)).sum()),
                "n_otus_before": int((before > 0).sum()),
                "n_otus_after_blanks": n_otus_after_blanks,
                "n_otus_after": int((after > 0).sum()),
                "driving_controls": "|".join(applicable),
            })
            df[s] = after
            total_removed += n_reads
            total_below += n_below

        report = pd.DataFrame(
            report_rows,
            columns=["eventID", "batch", "reads_before", "reads_after", "n_reads_removed",
                     "n_reads_below_min", "n_otus_reduced", "n_otus_removed", "n_otus_before",
                     "n_otus_after_blanks", "n_otus_after", "driving_controls"],
        )
        result = CleaningResult(
            method=self.method,
            batched=batched,
            n_controls=len(control_cols),
            n_samples=len(bio_cols),
            n_otus_flagged=n_otus_flagged,
            min_reads=self.min_reads,
            total_reads_removed=total_removed,
            reads_removed_below_min=total_below,
        )
        logger.info(
            f"cleaning ({self.method}): {result.n_controls} control(s), {result.n_samples} "
            f"sample(s), {n_otus_flagged} OTU(s) flagged, {total_removed} reads removed "
            f"({total_below} of them in counts below {self.min_reads})"
        )
        return df, report, result

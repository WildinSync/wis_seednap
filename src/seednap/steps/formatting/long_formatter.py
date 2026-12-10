"""Long formatter: reshape wide taxonomy+abundance tables to long format.

Run by the ``export`` step and the ``format-long`` command. Each
taxonomic-assignment method (DADA2 RDP, ecotag, BLAST) writes its
result as a wide table: one row per OTU/ASV (the clustered or denoised sequence
variant standing in for a taxon) with the taxonomy columns plus one numeric
column per sample holding that OTU's read count. This module normalises the
differing column names into one schema and reshapes the table to a long
"occurrence" layout: one row per (OTU, sample) pair with a single ``nb_reads``
count, dropping the zero counts that a wide table necessarily contains. It also
derives the lowest confidently assigned rank and the matching taxon name for
each row. The long table it produces is also the input to ``DarwinCoreBuilder``
(``create-gbif``).
"""

import logging
from pathlib import Path
from typing import Callable, Dict, List, Optional, Union, cast

import pandas as pd

from seednap.utils.taxonomy import TAXONOMIC_RANKS

logger = logging.getLogger(__name__)

# OTU flag column added by the clean step (seednap.steps.cleaning.processor.CONTROL_FLAG_COL).
CONTROL_FLAG_COL = "in_negative_control"
# Per-OTU annotation columns: never samples, carried onto every long row.
_ANNOTATION_COLS = ("ASV_ID", "pident", "is_contaminant_candidate", CONTROL_FLAG_COL)


def combine_original_and_cleaned(original: pd.DataFrame, cleaned: pd.DataFrame) -> pd.DataFrame:
    """Join the long tables before and after cleaning into one with both read counts.

    Every (sequence, eventID) row with reads before cleaning is kept: ``nb_reads`` becomes
    ``original_read_count`` and ``cleaned_read_count`` is added (0 when cleaning removed
    all of its reads). ``in_negative_control`` comes from the cleaned table; a row absent
    from it lost all its reads to a blank, so its OTU is in a negative control (True).

    Args:
        original: Long table of the uncleaned taxonomy table.
        cleaned: Long table of the cleaned taxonomy table.

    Returns:
        The original long table with ``original_read_count``, ``cleaned_read_count`` in
        place of ``nb_reads``, and ``in_negative_control``.

    Raises:
        ValueError: A table lacks ``sequence``/``eventID``/``nb_reads``, or a
            (sequence, eventID) pair is not unique (the rows could not be matched).
    """
    keys = ["sequence", "eventID"]
    for name, table in (("original", original), ("cleaned", cleaned)):
        missing = [c for c in keys + ["nb_reads"] if c not in table.columns]
        if missing:
            raise ValueError(f"{name} long table lacks column(s) {missing}")
        if table.duplicated(keys).any():
            raise ValueError(
                f"{name} long table has repeated (sequence, eventID) pairs, so original and "
                f"cleaned counts cannot be matched row by row"
            )
    keep = keys + ["nb_reads"] + ([CONTROL_FLAG_COL] if CONTROL_FLAG_COL in cleaned.columns else [])
    right = cleaned[keep].rename(columns={"nb_reads": "cleaned_read_count"})
    left = original.drop(columns=[CONTROL_FLAG_COL], errors="ignore")
    out = left.merge(right, on=keys, how="left", validate="one_to_one")
    dropped = out["cleaned_read_count"].isna()
    out["cleaned_read_count"] = out["cleaned_read_count"].fillna(0).astype(int)
    if CONTROL_FLAG_COL in out.columns:
        out[CONTROL_FLAG_COL] = out[CONTROL_FLAG_COL].where(~dropped, True).astype(bool)
    out = out.rename(columns={"nb_reads": "original_read_count"})
    cols = list(out.columns)
    cols.remove("cleaned_read_count")
    cols.insert(cols.index("original_read_count") + 1, "cleaned_read_count")
    return out[cols].reset_index(drop=True)


class LongFormatter:
    """
    Reshape taxonomic assignment outputs to long format.

    This class converts the wide outputs of the different taxonomic assignment
    methods (DADA2, ecotag, BLAST) into one standardized long table (one row per
    OTU x sample with reads).
    """

    def __init__(self) -> None:
        """Initialize the long formatter with the standard taxonomic rank list."""
        self.taxonomic_ranks = list(TAXONOMIC_RANKS)

    def _add_rank(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Add taxonomic rank column based on lowest available taxonomic level.

        Records, for each OTU, the finest rank at which the assignment is
        considered reliable. A species name containing "/" is a tie between
        several species (an ambiguous hit, common with short markers) and is
        treated as resolved only to genus; the "/" species string is then blanked
        on rows whose rank is coarser than species.

        Args:
            df: DataFrame with taxonomic columns (``species``, ``genus``,
                ``family`` are read; others may be present).

        Returns:
            A copy of ``df`` with an added ``rank`` column (one of ``species``,
            ``genus``, ``family``, ``higher``) and the ``species`` column cleaned
            of "/"-ambiguous values on non-species rows.

        Logic:
            - species: If species column has no "/" and is not NA
            - genus: If genus is not NA but species has "/" or is NA
            - family: If family is not NA but genus is NA
            - higher: For any higher taxonomic level
        """
        df = df.copy()

        def determine_rank(row: pd.Series) -> str:
            """Return the lowest taxonomic rank with a valid assignment for one row.

            Args:
                row: One OTU row; read keys ``species``, ``genus``, ``family``.

            Returns:
                The rank label ``species``, ``genus``, ``family``, or ``higher``.
            """
            # Check if species is valid (no "/" and not NA)
            species_valid = pd.notna(row.get("species")) and "/" not in str(
                row.get("species")
            )

            if species_valid:
                return "species"
            elif pd.notna(row.get("genus")):
                return "genus"
            elif pd.notna(row.get("family")):
                return "family"
            else:
                return "higher"

        df["rank"] = df.apply(determine_rank, axis=1)

        # Clean species column: if rank is not species and species contains "/", set to NA
        if "species" in df.columns:
            df.loc[
                (df["rank"] != "species") & (df["species"].str.contains("/", na=False)),
                "species",
            ] = pd.NA

        return df

    def _add_taxon(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Add taxon column containing the lowest available taxonomic assignment.

        Picks the single name that best labels each OTU: the value at the row's
        ``rank``, or for ``higher`` rows the first populated rank walking down
        from order. This becomes ``scientificName`` in the DarwinCore output.

        Args:
            df: DataFrame with a ``rank`` column (as added by ``_add_rank``) and
                taxonomic columns.

        Returns:
            A copy of ``df`` with an added ``taxon`` column (the chosen name, or
            None if no rank is populated).

        Logic:
            - If rank is 'species': use species column
            - If rank is 'genus': use genus column
            - If rank is 'family': use family column
            - If rank is 'higher': use first available of order, class, phylum, kingdom
        """
        df = df.copy()

        def get_taxon(row: pd.Series) -> Optional[str]:
            """Return the taxon name at the row's rank, or the lowest filled higher rank.

            Args:
                row: One OTU row; read keys ``rank`` plus the taxonomic columns
                    ``species``/``genus``/``family``/``order``/``class``/
                    ``phylum``/``kingdom``.

            Returns:
                The taxon name string, or None if the relevant rank columns are
                all empty.
            """
            rank = row.get("rank")

            if rank == "species":
                return cast(Optional[str], row.get("species"))
            elif rank == "genus":
                return cast(Optional[str], row.get("genus"))
            elif rank == "family":
                return cast(Optional[str], row.get("family"))
            elif rank == "higher":
                # Return first non-NA value from higher ranks
                for col in ["order", "class", "phylum", "kingdom"]:
                    if pd.notna(row.get(col)):
                        return cast(Optional[str], row.get(col))
            return None

        df["taxon"] = df.apply(get_taxon, axis=1)

        return df

    def _transform_to_long_format(
        self, df: pd.DataFrame, taxonomic_cols: List[str]
    ) -> pd.DataFrame:
        """
        Transform wide format (samples as columns) to long format (samples as rows).

        Reshapes the OTU-by-sample read-count matrix into one row per
        (OTU, sample) pair: each sample's numeric column becomes an ``eventID``
        value and its count a ``nb_reads`` value (one occurrence per row). Sample columns are detected as the numeric columns
        that are neither taxonomy nor per-OTU annotation columns. Per-OTU
        annotations (``ASV_ID``, ``pident``, ``is_contaminant_candidate``) are
        carried onto every resulting sample row, and rows with zero reads are
        dropped (a wide matrix is mostly zeros: an OTU is absent from most
        samples).

        Args:
            df: DataFrame in wide format (taxonomy columns plus one numeric
                read-count column per sample).
            taxonomic_cols: Taxonomic column names to keep as identifier columns
                during the reshape.

        Returns:
            DataFrame in long format: the ``taxonomic_cols``, any present
            annotation columns, plus ``eventID`` (sample name) and ``nb_reads``
            (integer read count > 0).

        Raises:
            ValueError: If no per-sample numeric read-count columns can be found
                (i.e. every non-taxonomy, non-annotation column is non-numeric),
                which usually means the wrong table was passed.
        """
        # Sample columns are everything that's NOT a known non-sample column.
        # The post-Commit-F BLAST schema includes per-OTU annotations (ASV_ID,
        # pident, is_contaminant_candidate) that must NOT be treated as samples.
        # We identify samples by being numeric and not in the taxonomic / annotation set.
        non_sample_known = set(taxonomic_cols) | set(_ANNOTATION_COLS)
        sample_cols = [
            col for col in df.columns
            if col not in non_sample_known
            and pd.api.types.is_numeric_dtype(df[col])
        ]

        if len(sample_cols) == 0:
            non_numeric_cols = [
                col for col in df.columns
                if col not in non_sample_known
                and not pd.api.types.is_numeric_dtype(df[col])
            ]
            raise ValueError(
                "No per-sample read-count columns found in the input table. The "
                "long-format export expects a wide-format CSV where each sample is its own "
                "numeric column (one column per eventID, holding integer read "
                "counts) alongside the taxonomy columns (kingdom, phylum, class, "
                "order, family, genus, species, sequence). After excluding the "
                "taxonomy and per-OTU annotation columns (ASV_ID, pident, "
                "is_contaminant_candidate), none of the remaining columns were "
                f"numeric. Remaining columns were: {non_numeric_cols}. Check that "
                "you passed the wide abundance/taxonomy table from the taxonomy "
                "step (e.g. <marker>_<method>.csv), and that sample columns contain "
                "numeric read counts rather than text."
            )

        # Carry annotation columns through the melt as id_vars so they survive
        # to the long-format output (per-OTU info should appear on every sample row).
        annotation_cols = [c for c in _ANNOTATION_COLS if c in df.columns]

        df_long = df.melt(
            id_vars=taxonomic_cols + annotation_cols,
            value_vars=sample_cols,
            var_name="eventID",
            value_name="nb_reads",
        )

        # Filter out zero counts
        df_long = df_long[df_long["nb_reads"] > 0]

        return df_long

    def from_method(
        self,
        method: str,
        input_path: Union[str, Path],
        output_path: Optional[Union[str, Path]] = None,
        add_rank: bool = True,
        add_taxon: bool = True,
    ) -> pd.DataFrame:
        """
        Dispatch to the correct formatter based on taxonomy method name.

        Args:
            method: Taxonomy method ('dada2', 'ecotag', 'blast').
            input_path: Path to taxonomy CSV file.
            output_path: Optional path to output long-format CSV file.
            add_rank: Whether to add 'rank' column (default: True).
            add_taxon: Whether to add 'taxon' column (default: True).

        Returns:
            DataFrame in long format.

        Raises:
            ValueError: If method is not recognised.
        """
        dispatch: Dict[str, Callable[..., pd.DataFrame]] = {
            "dada2": self.from_dada2_rdp,
            "ecotag": self.from_ecotag,
            "blast": self.from_blast,
        }
        formatter_fn = dispatch.get(method)
        if formatter_fn is None:
            raise ValueError(
                f"Unknown taxonomy method '{method}'. "
                f"Supported: {', '.join(dispatch)}"
            )
        return formatter_fn(input_path, output_path, add_rank, add_taxon)

    def from_dada2_rdp(
        self,
        input_path: Union[str, Path],
        output_path: Optional[Union[str, Path]] = None,
        add_rank: bool = True,
        add_taxon: bool = True,
        _source_format: str = "dada2",
    ) -> pd.DataFrame:
        """
        Convert DADA2 RDP taxonomic assignment output to long format.

        This method:
        1. Reads DADA2 output CSV (wide format with sample columns)
        2. Keeps taxonomic columns: kingdom, phylum, class, order, family, genus, species, sequence
        3. Transforms to long format (samples become rows)
        4. Filters out zero read counts
        5. Optionally adds 'rank' column (determined from taxonomic assignment)
        6. Optionally adds 'taxon' column (lowest available taxonomic level)
        7. Exports to CSV (if output_path specified)

        Args:
            input_path: Path to DADA2 output CSV file
            output_path: Optional path to output long-format CSV file
            add_rank: Whether to add 'rank' column (default: True)
            add_taxon: Whether to add 'taxon' column (default: True)
            _source_format: Internal label naming the actual source format
                (dada2/blast) for the INFO log line. The BLAST output shares
                this DADA2-shaped path; this parameter keeps the log truthful
                about which method produced the input.

        Returns:
            DataFrame in long format

        Raises:
            FileNotFoundError: If input file does not exist
            ValueError: If required columns are missing
        """
        input_path = Path(input_path)

        if not input_path.exists():
            raise FileNotFoundError(
                f"Taxonomy results file not found: {input_path}. This is the "
                f"per-marker taxonomy CSV produced by the taxonomy step (e.g. "
                f"outputs/<marker>_<method>.csv). Check the "
                f"path is correct; if you are resuming a pipeline, the file may "
                f"have been moved or deleted -- re-run the taxonomy step, or point "
                f"--input at the existing taxonomy CSV."
            )

        logger.info(f"Converting {_source_format} output to long format: {input_path}")

        # Read CSV
        try:
            df = pd.read_csv(input_path)
        except (pd.errors.EmptyDataError, pd.errors.ParserError) as e:
            raise ValueError(
                f"Could not read the taxonomy CSV '{input_path}': the file is "
                f"empty or is not valid CSV ({e}). Confirm the path points at the "
                f"taxonomy-step output CSV (not a FASTA, log, or binary), and that "
                f"the file is not truncated or zero-length -- a failed or "
                f"interrupted upstream taxonomy step can leave an empty file behind."
            ) from e

        # Remove X column if present (R index column)
        if "X" in df.columns:
            df = df.drop(columns=["X"])

        # Normalize BLAST/post-processor schema. Commits A-G produce a
        # `Sequence` column (capital S) and use the literal string "Unassigned"
        # for missing taxonomy. Map them back to the lowercase / NaN form the
        # rank-determination logic expects.
        if "Sequence" in df.columns and "sequence" not in df.columns:
            df = df.rename(columns={"Sequence": "sequence"})
        for col in TAXONOMIC_RANKS:
            if col in df.columns:
                df[col] = df[col].replace("Unassigned", pd.NA)

        # Define taxonomic columns to keep
        taxonomic_cols = [*TAXONOMIC_RANKS, "sequence"]

        # Check required columns exist
        missing_cols = [col for col in taxonomic_cols if col not in df.columns]
        if missing_cols:
            raise ValueError(
                f"Taxonomy CSV '{input_path}' is missing required columns: "
                f"{missing_cols}. Long formatting needs all of: kingdom, phylum, "
                f"class, order, family, genus, species, sequence (a capital-S "
                f"'Sequence' is auto-mapped to 'sequence'). The usual cause is "
                f"pointing at the wrong file (e.g. the raw ASV count table instead "
                f"of the taxonomy-merged table) or a taxonomy method whose column "
                f"names were not normalised. Pass the taxonomy-step output for this "
                f"marker, or rename the columns to match the standard schema."
            )

        # Transform to long format
        df_long = self._transform_to_long_format(df, taxonomic_cols)

        # Add rank and taxon if requested
        if add_rank:
            df_long = self._add_rank(df_long)

        if add_taxon:
            if "rank" not in df_long.columns:
                df_long = self._add_rank(df_long)
            df_long = self._add_taxon(df_long)

        # Reorder columns
        final_cols = [*TAXONOMIC_RANKS]
        if "taxon" in df_long.columns:
            final_cols.append("taxon")
        if "rank" in df_long.columns:
            final_cols.append("rank")
        final_cols.extend(["sequence", "nb_reads", "eventID"])
        # Preserve the contaminant annotation so create-gbif can surface contamination_flag.
        # _transform_to_long_format carries it through the melt; the column is only present
        # when taxonomy.contaminants was set (else create-gbif defaults the flag to False).
        if "is_contaminant_candidate" in df_long.columns:
            final_cols.append("is_contaminant_candidate")
        if CONTROL_FLAG_COL in df_long.columns:  # added by the clean step
            final_cols.append(CONTROL_FLAG_COL)

        df_out = df_long[final_cols]

        # Write output if path specified
        if output_path:
            output_path = Path(output_path)
            output_path.parent.mkdir(parents=True, exist_ok=True)
            df_out.to_csv(output_path, index=False)
            logger.info(f"Wrote long-format output to {output_path}")

        return df_out

    def from_ecotag(
        self,
        input_path: Union[str, Path],
        output_path: Optional[Union[str, Path]] = None,
        add_rank: bool = True,
        add_taxon: bool = True,
    ) -> pd.DataFrame:
        """
        Convert ecotag (OBITools) output to long format.

        Ecotag output has different column names:
        - family_name → family
        - genus_name → genus
        - species_name → species
        - order_name → order

        This method:
        1. Reads ecotag output CSV
        2. Renames ecotag-specific columns to standard names
        3. Adds placeholder kingdom, phylum, class columns (as NA)
        4. Drops ecotag-specific metadata columns: the named columns
           id, definition, count, scientific_name, plus any column whose
           name contains best_identity, best_match, match_count,
           species_list, or taxid (pattern-matched)
        5. Performs same transformation as DADA2 (long format, add rank/taxon)
        6. Exports to CSV (if output_path specified)

        Args:
            input_path: Path to ecotag output CSV file
            output_path: Optional path to output long-format CSV file
            add_rank: Whether to add 'rank' column (default: True)
            add_taxon: Whether to add 'taxon' column (default: True)

        Returns:
            DataFrame in long format

        Raises:
            FileNotFoundError: If input file does not exist
            ValueError: If required columns are missing
        """
        input_path = Path(input_path)

        if not input_path.exists():
            raise FileNotFoundError(
                f"Ecotag results file not found: {input_path}. This is the "
                f"per-marker ecotag taxonomy CSV produced by the taxonomy step "
                f"(e.g. outputs/<marker>_ecotag.csv). Check "
                f"the path is correct; if you are resuming a pipeline, the file may "
                f"have been moved or deleted -- re-run the ecotag taxonomy step, or "
                f"point --input at the existing ecotag CSV."
            )

        logger.info(f"Converting ecotag output to long format: {input_path}")

        # Read CSV
        try:
            df = pd.read_csv(input_path)
        except (pd.errors.EmptyDataError, pd.errors.ParserError) as e:
            raise ValueError(
                f"Could not read the ecotag taxonomy CSV '{input_path}': the file "
                f"is empty or is not valid CSV ({e}). Confirm the path points at "
                f"the ecotag taxonomy-step output CSV (not a FASTA, log, or "
                f"binary), and that the file is not truncated or zero-length -- a "
                f"failed or interrupted upstream taxonomy step can leave an empty "
                f"file behind."
            ) from e

        # Remove X column if present
        if "X" in df.columns:
            df = df.drop(columns=["X"])

        # Rename ecotag columns to standard names
        rename_map = {
            "family_name": "family",
            "genus_name": "genus",
            "species_name": "species",
            "order_name": "order",
        }
        df = df.rename(columns=rename_map)

        # The pipeline's linked ecotag table uses the shared post-processor
        # schema (capital-S `Sequence`, literal "Unassigned"); map it to the
        # lowercase / NaN form the rank logic expects, as from_dada2_rdp does.
        if "Sequence" in df.columns and "sequence" not in df.columns:
            df = df.rename(columns={"Sequence": "sequence"})
        for col in TAXONOMIC_RANKS:
            if col in df.columns:
                df[col] = df[col].replace("Unassigned", pd.NA)

        # Add placeholder columns for kingdom, phylum, class
        df["kingdom"] = pd.NA
        df["phylum"] = pd.NA
        df["class"] = pd.NA

        # Define columns to keep
        taxonomic_cols = [*TAXONOMIC_RANKS, "sequence"]

        # Check required columns exist
        missing_cols = [col for col in taxonomic_cols if col not in df.columns]
        if missing_cols:
            raise ValueError(
                f"Ecotag CSV '{input_path}' is missing required long-format columns after "
                f"renaming: {missing_cols}. from_ecotag maps "
                f"family_name/genus_name/species_name/order_name to "
                f"family/genus/species/order and auto-adds kingdom/phylum/class, so "
                f"the real gap is among: order, family, genus, species, sequence. A "
                f"missing 'sequence' usually means this is the raw obitab/ecotag "
                f"table that was not yet linked with the abundance table; run the "
                f"ecotag link-with-abundance step first, then format with "
                f"--format ecotag."
            )

        # Drop ecotag-specific metadata columns
        cols_to_drop = ["id", "definition", "count", "scientific_name"]

        # Also drop columns matching certain patterns
        pattern_cols_to_drop = [
            col
            for col in df.columns
            if any(
                pattern in col
                for pattern in [
                    "best_identity",
                    "best_match",
                    "match_count",
                    "species_list",
                    "taxid",
                ]
            )
        ]
        cols_to_drop.extend(pattern_cols_to_drop)

        # Drop columns that exist
        cols_to_drop = [col for col in cols_to_drop if col in df.columns]
        if cols_to_drop:
            df = df.drop(columns=cols_to_drop)

        # Transform to long format
        df_long = self._transform_to_long_format(df, taxonomic_cols)

        # Add rank and taxon if requested
        if add_rank:
            df_long = self._add_rank(df_long)

        if add_taxon:
            if "rank" not in df_long.columns:
                df_long = self._add_rank(df_long)
            df_long = self._add_taxon(df_long)

        # Reorder columns
        final_cols = [*TAXONOMIC_RANKS]
        if "taxon" in df_long.columns:
            final_cols.append("taxon")
        if "rank" in df_long.columns:
            final_cols.append("rank")
        final_cols.extend(["sequence", "nb_reads", "eventID"])
        # Preserve the contaminant annotation so create-gbif can surface contamination_flag
        # (same as from_dada2_rdp); the filter below drops it harmlessly when absent.
        final_cols.append("is_contaminant_candidate")
        final_cols.append(CONTROL_FLAG_COL)  # added by the clean step

        # Only include columns that exist
        final_cols = [col for col in final_cols if col in df_long.columns]
        df_out = df_long[final_cols]

        # Write output if path specified
        if output_path:
            output_path = Path(output_path)
            output_path.parent.mkdir(parents=True, exist_ok=True)
            df_out.to_csv(output_path, index=False)
            logger.info(f"Wrote long-format output to {output_path}")

        return df_out

    def from_blast(
        self,
        input_path: Union[str, Path],
        output_path: Optional[Union[str, Path]] = None,
        add_rank: bool = True,
        add_taxon: bool = True,
    ) -> pd.DataFrame:
        """
        Convert BLAST output to long format.

        BLAST taxonomy output already shares the DADA2 wide-table schema (the
        post-processor emits the same columns), so this simply delegates to
        ``from_dada2_rdp`` with a ``blast`` source label for the log.

        Args:
            input_path: Path to BLAST output CSV file
            output_path: Optional path to output long-format CSV file
            add_rank: Whether to add 'rank' column (default: True)
            add_taxon: Whether to add 'taxon' column (default: True)

        Returns:
            DataFrame in long format

        Raises:
            FileNotFoundError: If the input file does not exist.
            ValueError: If the CSV is empty/invalid or required columns are
                missing.
        """
        # BLAST output should already be in a similar format to DADA2
        return self.from_dada2_rdp(
            input_path, output_path, add_rank, add_taxon, _source_format="blast"
        )

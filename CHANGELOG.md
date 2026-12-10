# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Ligation demultiplexing: tags agreement check (`demultiplex.tags_agreement`,
  default `true`; `--no-tags-agreement` on `seednap demultiplex`). A pair is
  still assigned to a sample by its R1 tag; every other tag found on the pair
  (the R2 tag, or a tag at the read-through end of R1/R2) must name the same
  sample, otherwise the pair is discarded. Pairs with no other tag found are
  kept. Counts per sample in `demux/logs/<sample>_demux_counts.tsv`.
- Report, ligation runs: the first read-tracking step is now `tag_assigned`
  (was mislabelled `raw`), followed by `tags_agreed` and `primer_found`; new
  per-sample columns `orient_fwd`, `orient_rev` and `pct_R1_fwd_primer` (check
  that the R1/R2 re-orientation worked); the library table adds tags disagree
  and primer-found counts; the abstract and run summary give the library read
  pairs and the tag-assigned pairs instead of calling the latter "raw".
- Report: the Controls and contamination table shows each feature's ID and
  sequence.
- Report: the Per-sample detail table now gives the number of ASVs/OTUs per
  sample at each step from where they are created to the end of cleaning
  (DADA2: `merged`, `nonchim`; SWARM: `clustered`; then after the blanks and
  after `min_reads`). The read counts and % retained columns were removed
  from it (they are in the Read tracking table). The DADA2 step writes the
  per-sample counts to `feature_counts_per_sample.csv`; for a run made before
  that file existed, `nonchim` is taken from `seqtab_clean.csv`.
- Error-explainability module with a `seednap explain` command: errors carry
  stable codes and actionable what / why / how-to-fix detail, and the codes can
  be looked up from the CLI.
- Sample discovery now finds per-sample FASTQs inside per-library / per-run
  subdirectories of `paths.raw_data`, not only at the top level, so
  already-demultiplexed data organized one folder per library is processed
  without flattening. Sample names must be unique across subfolders (an
  ambiguous name is rejected rather than guessed).
- DADA2-by-library (`dada2.per_library`) now derives the sample-to-library
  grouping from the per-library subfolders of `raw_data` when no metadata is
  configured, instead of silently falling back to a single-batch run.
- Early heavy-read-loss warning at the trim step: if primer trimming discards
  more than `report.warn_step_loss_pct` of the reads (summed across the run), a
  loud `[WARN]` is logged immediately, before the long downstream steps, naming
  the likely cause and fix. The textbook case is feeding already-primer-trimmed
  FASTQs into the default `trimming.discard_untrimmed: true` path (set it to
  `false`); a genuine low yield (off-target amplification, primer mismatch) is
  flagged too so the warning is not misread.

### Changed

- Config: sample sheets move to a top-level `metadata:` block.
  `report.sample_metadata` is now `metadata.samples` (per-sample sheet, read by
  `clean` and DADA2 `per_library`) and `demultiplex.metadata` is
  now `metadata.demultiplexing` (tag sheet, read by `demultiplex`). The old
  names still load, moved with a `[WARN]`.
- The per-sample sheet's sample column is `material_sample_id` (`eventID` /
  `samp_name` still accepted; `material_sample_id` wins when several exist).
- Cleaning reworked:
  - Negative controls come from the sample sheet's `samp_category` /
    `neg_cont_type` columns (spelling tolerated); the sample name is only used
    for rows without a `samp_category`.
  - Blanks are matched to samples by a batch column, `cleaning.batch_by`
    (default `extraction_batch_id`). A blank with no batch value cleans every
    sample. `batch_by: all`, or a column missing from the sheet, makes every
    blank clean every sample. This replaces the extraction-blank /
    `extraction_ID` vs PCR-blank rule.
  - New `cleaning.method`: `subtract` (default) removes the blank's read count
    (the largest applicable blank, never below 0); `remove_all` sets the
    feature to 0.
  - `cleaning.mode` is now `flag` (default; the long export has
    `original_read_count` and `cleaned_read_count`) or `remove` (the long
    export has only the cleaned count, as `nb_reads`). The old
    `mode: subtract` is rejected with a pointer to the new keys.
  - Without `metadata.samples`, `clean` still runs: blanks are found by name
    and every blank cleans every sample, with one `[WARN]`. A cleaning error
    now fails the step instead of skipping it.
  - New `cleaning.min_reads` (default 10): after the blanks, a
    sample's count below the threshold is set to 0. The cleaned count
    (`cleaned_read_count`, or `nb_reads` with `mode: remove`) includes both.
  - `cleaning_report.csv` gains `batch`, `n_otus_reduced`,
    `n_reads_below_min`, and the ASVs/OTUs with reads per sample before
    cleaning, after the blanks and after `min_reads` (`n_otus_before`,
    `n_otus_after_blanks`, `n_otus_after`).
  - `seednap clean`: `--mode` is replaced by `--method` and `--batch-by`;
    new `--min-reads` (default 10).
  - `create-gbif` accepts a long table with `cleaned_read_count`.
- `in_negative_control` is carried into the long export instead of being read
  as a sample column.

- **Breaking:** the long-format export is no longer called "GBIF". It is a
  plain wide-to-long reshape, not a GBIF submission file. The `export` step now
  writes `<marker>_<method>_long.csv` (was `_gbif.csv`), the config key is
  `export.long` (was `export.gbif`; an old key fails at load with a message
  naming the new one), and the manual command is `format-long` (was
  `format-gbif`, default suffix `_long.csv`). The DarwinCore/GBIF submission
  builder `create-gbif` is unchanged and stays a standalone command.
- `seednap init` templates (`--minimal`, default, and `--full`) are rewritten:
  both match the current parameters, primers are
  filled in from the bundled primer list for known markers, and the default
  output is `<marker>.yaml` in the current directory. `pipeline.steps` now comes
  first, and `demultiplex` is not in the default steps.
- `config/markers/` examples are regenerated with `seednap init` (placeholder paths);
  the dataset-specific `teleo_rhone.yaml` and `mam07_dada2.yaml` are removed.

- Pipeline stage enable/disable now flows through a single `pipeline.steps`
  config model with dependency validation, replacing the previous scattered
  per-stage toggles.
- Standardized the documentation for accuracy and a consistent structure so the
  docs match the implementation.
- The shipped reference marker configs now use placeholder `raw_data` / metadata
  paths, so an unedited run fails the config preflight instead of silently
  processing a bundled example dataset.

### Removed

- Sampling metadata in the HTML report's Dataset section (location, sites,
  dates, depth, institution) and the `--field-metadata` option of `seednap
  report`. The report documents the bioinformatic run only and no longer reads
  the per-sample sheet.
- `report.project_metadata` and the `--project-metadata` option of `seednap
  report`, `seednap manifest` and `seednap clean`. It only filled a few lines of
  the HTML report (recorder, sequencing method). An old config that still sets
  it loads with a `[WARN]`. `create-gbif` keeps its PROJECT_METADATA argument.
- The DECIPHER (IdTaxa) taxonomy method. `taxonomy.method: decipher`, the
  `decipher` choice of `assign-taxonomy` and `format-gbif -f`, the
  `--trained-classifier` / `--confidence-threshold` / `--processors` options of
  `assign-taxonomy`, and the `bioconductor-decipher` conda pin are gone. A
  leftover `taxonomy.databases.decipher` block in an old config is ignored.

### Fixed

- DADA2-by-library: a lab CSV shared by several markers is now filtered on
  `pcr_primer_forward`, so a sample listed for two markers in different
  libraries no longer gets the other marker's library.
- DADA2-by-library: the `raw_data` subfolder grouping is now used whenever the
  metadata has no library column, including when `report.sample_metadata` is
  set only for the report (it was previously ignored, giving a single batch).
- DADA2-by-library now honors `dada2.pool` (pooling within each library);
  it was silently ignored.
- Correctness sweep across the pipeline focused on data integrity, removing
  silent fallbacks (fallbacks now warn or fail loudly), and catching
  wrong-environment misconfiguration earlier.
- The run report now reads the per-sample Cutadapt logs from the trim step's
  output directory, so raw and trimmed read counts (and `% retained`) are
  reported instead of `NA`.
- The trim step clears stale outputs from a previous run before writing, so a
  re-run that finds a different sample set cannot reuse the earlier run's
  trimmed reads downstream.
- Sample discovery fails loudly when `paths.raw_data` holds no FASTQ files,
  instead of returning an empty list and producing an empty run.
- Standalone CLI commands: `trim` no longer crashes on a shallow output path;
  `clean` no longer treats per-OTU annotation columns as biological samples;
  `create-gbif` normalizes eventID separators and warns or fails on a
  zero-match metadata join (rather than silently emitting blank dates and
  coordinates); `assign-taxonomy --config` uses the marker config's BLAST
  parameters; `format-gbif` logs the actual input format.

## [0.1.0]

- Initial alpha release of the SeeDNAP eDNA metabarcoding pipeline.

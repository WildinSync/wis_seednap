# Long-format Export and GBIF Submission

<img src="../media/divider.svg" width="100%" alt="">

How to reshape a taxonomy table into long format, and how to turn that long table into a DarwinCore-compliant occurrence CSV for GBIF publishing.

There are two separate stages:

1. **Long-format export** (`export` pipeline step, or `format-long` by hand): reshape the wide taxonomy table (one column per sample) into a long table (one row per OTU/ASV x sample with reads). This is a plain reshape for analysis; it is not a GBIF submission file.
2. **GBIF submission** (`create-gbif`, standalone command only): merge the long table with sample and project metadata into a DarwinCore occurrence table. GBIF (the Global Biodiversity Information Facility) is the public repository the lab submits occurrence records to; DarwinCore is the standardised vocabulary it ingests (`eventID`, `scientificName`, `decimalLatitude`, and so on). This stage is not a pipeline step and has no YAML key.

<p align="center">
  <img src="../media/export-flow.svg" width="100%" alt="export flow: wide taxonomy table to format-long to long table to create-gbif (joined with sample and project metadata on eventID) to the DarwinCore occurrence CSV">
</p>

<details>
<summary><b>Running export automatically as the pipeline <code>export</code> step</b></summary>

The pipeline runs the same long-format conversion automatically when `export` is in `pipeline.steps`. It writes `<paths.output>/<marker>_<method>_long.csv` and honours the `export.long.add_rank` / `export.long.add_taxon` config keys (both default `true`). If a `clean` step ran before `export` (decontamination against the blank/negative-control samples), `cleaning.mode` sets the count columns: `flag` (default) replaces `nb_reads` with `original_read_count` and `cleaned_read_count`, keeping every row that had reads before cleaning; `remove` writes only the cleaned count as `nb_reads`. Both add `in_negative_control` (the OTU/ASV has reads in a blank). The cleaned count includes both the blank cleaning and `cleaning.min_reads` (counts below it, default 10, are set to 0). `create-gbif` accepts either layout and uses the cleaned count. The `format-long` command is the manual equivalent for working from existing files. See [configuration.md](configuration.md) for the `export` block and [pipeline-steps.md](pipeline-steps.md) for the step model.

</details>

## 🔄 Step 1: Long format (`export` step / `format-long`)

Converts the wide taxonomy table into long format. A wide taxonomy table has one row per OTU or ASV (an OTU is a cluster of similar sequences; an ASV is a single denoised sequence variant; both stand in for a taxon) and one numeric column per sample holding that sequence's read count. Long format has one row per sample-OTU observation, with a single `nb_reads` count.

<p align="center">
  <img src="../media/reshape.svg" width="100%" alt="format-long reshape: a wide OTU-by-sample table melted into a long table with one row per non-zero observation, eventID = sample and nb_reads = count">
</p>

```bash
seednap format-long outputs/teleo_blast.csv -f blast -o outputs/teleo_blast_long.csv
```

| Flag | Type | Default | Meaning |
|---|---|---|---|
| `INPUT_FILE` (arg) | path | required | Wide taxonomy CSV from the taxonomy step |
| `-f` / `--format` | choice | required | Input parser: `dada2`, `ecotag`, or `blast` |
| `-o` / `--output` | path | `<input_stem>_long.csv` | Output path |

`blast` is parsed identically to `dada2` (same wide-table schema). `ecotag` differs: it renames `*_name` columns and drops ecotag metadata columns before reshaping.

### What it does

1. Normalises upstream schema differences first: a capital-S `Sequence` column is renamed to `sequence`, and the literal `Unassigned` taxonomy value is mapped to empty so it is treated as a gap, not a real name.
2. Reshapes wide format to long (one row per sample-OTU pair), excluding the per-OTU annotation columns `ASV_ID`, `pident`, and `is_contaminant_candidate` from the sample set.
3. Drops zero-count observations.
4. Adds a `rank` column (`species`, `genus`, `family`, or `higher`) when `add_rank` is set: the finest rank that is confidently assigned. A species name containing `/` is an ambiguous tie between species and is treated as resolved only to genus.
5. Adds a `taxon` column (the lowest available taxonomic name) when `add_taxon` is set; this becomes `scientificName` in the final DarwinCore output.

On the manual `format-long` command, `rank` and `taxon` are always added. On the pipeline `export` step they are controlled by `export.long.add_rank` and `export.long.add_taxon` (both default `true`).

### Output columns

`kingdom`, `phylum`, `class`, `order`, `family`, `genus`, `species`, `taxon`, `rank`, `sequence`, `nb_reads`, `eventID`.

The `is_contaminant_candidate` column is also appended when the upstream taxonomy table carried it (that is, when `taxonomy.contaminants` was set). `create-gbif` reads this column to populate `contamination_flag`. Likewise `in_negative_control` is appended when the table came from the `clean` step.

## 🌍 Step 2: GBIF / DarwinCore submission (`create-gbif`)

Standalone command, not a pipeline step. Merges the long-format taxonomy table with sample and project metadata to produce a full DarwinCore occurrence CSV.

```bash
seednap create-gbif outputs/teleo_blast_long.csv sample_metadata.csv project_metadata.csv output.csv
```

| Argument / flag | Type | Default | Meaning |
|---|---|---|---|
| `TAXONOMY_RESULTS` (arg) | path | required | Long-format table from the `export` step or `format-long` |
| `SAMPLE_METADATA` (arg) | path | required | Per-sample metadata CSV |
| `PROJECT_METADATA` (arg) | path | required | Single-row project metadata CSV |
| `OUTPUT` (arg) | path | required | Destination DarwinCore CSV |
| `--summarise-pcr` | flag | `false` | Collapse PCR replicates and sum reads |
| `--skip-enrichment` | flag | `false` | Skip NCBI/WORMS higher-taxonomy lookup |

### What it does

1. Validates inputs up front: coordinate ranges, `env_medium` values, date formats, and required metadata columns (see below). Invalid input raises a clear error instead of writing a corrupt submission.
2. Optionally summarises PCR replicates (`--summarise-pcr`).
3. Removes control samples by name (see [Control removal](#control-removal) below).
4. Looks up primer and `target_gene` details from the bundled `primers_list.csv`, then filters non-target taxa for the marker and sums reads per sample.
5. Maps `env_medium` to ENVO terms, merges sample metadata (coordinates, dates, depth) on a normalised `eventID` key (see [eventID matching](#eventid-matching) below), and assigns a deterministic `occurrenceID`.
6. Enriches missing `kingdom`/`phylum`/`class` via NCBI and WORMS unless skipped.
7. Propagates the upstream `is_contaminant_candidate` flag into a `contamination_flag` boolean. Rows are never dropped on this flag; it is informational and downstream decides what to do.
8. Validates that every required DarwinCore output field is populated, then writes the CSV.

The output has 39 columns, including `scientificName` (the lowest assigned name), six taxonomic ranks (`kingdom` through `genus`), occurrence/event fields, location fields, sequencing fields, and `contamination_flag`.

> [!WARNING]
> Looking up an unknown marker hard-fails. If `project_metadata.marker` is not in the bundled `primers_list.csv`, the build aborts rather than emitting blank `target_gene` and primer columns.

### Options

| Option | Meaning |
|---|---|
| `--summarise-pcr` | Group replicates of the same sample and sum their reads. Replicates are detected by a trailing two-digit suffix on `eventID` matching `_NN` (for example `S1_01`, `S1_02` collapse to `S1`). |
| `--skip-enrichment` | Skip the NCBI/WORMS API calls. `class` is carried from the upstream taxonomy, but `kingdom` and `phylum` are populated only by enrichment, so they stay blank when it is skipped. |

<details>
<summary><b><code>occurrenceID</code> construction</b></summary>

The `occurrenceID` is `marker:eventID:sha256(sequence)[:8]` (literal `NOSEQ` in place of the hash when a row has no sequence). The 8-character hash is the first eight hex digits of the SHA-256 digest of the uppercased sequence. The ID is deterministic across re-runs of the same data, so resubmitting a dataset replaces records in GBIF rather than duplicating them.

</details>

<details>
<summary><b><a name="eventid-matching"></a>eventID matching (normalisation and join behaviour)</b></summary>

Sample metadata is joined to the taxonomy table on a normalised `eventID`: any run of `.`, `_`, or `-` is collapsed to a single `-` and the result is upper-cased before matching. This is because the R taxonomy step rewrites a dashed identifier such as `DAR-2023-0025` to the dotted `DAR.2023.0025` when it becomes a column name, while the metadata sheet keeps the dashed form; the two forms must still join. The matched (canonical, dashed) `eventID` is what is written to GBIF.

If the normalised keys still collide (two metadata rows differing only by separators), the build aborts so reads are not fanned out. If the join matches ZERO rows the build aborts (every date and coordinate would be blank); if it matches some but not all rows, a `[WARN]` lists the unmatched `eventID`s and those rows ship with blank location/date fields.

</details>

### 🔑 Taxonomy enrichment and the NCBI API key

Taxonomic assignment usually resolves a read to a low rank (species or genus) but leaves the higher ranks blank, because a marker's reference database does not store the full lineage. GBIF expects those higher ranks. Enrichment fills the missing `kingdom`/`phylum`/`class` cells by looking each name up in NCBI Taxonomy (via the Entrez API) first and, when that returns nothing, in WORMS (the World Register of Marine Species). Provide an NCBI API key in a `.env` file at the project root:

```text
NCBI_API_KEY=your_key_here
```

Get a key at https://www.ncbi.nlm.nih.gov/account/settings/.

Without an NCBI API key the enrichment step is skipped entirely (it logs a `[WARN]` and returns the table unchanged), so the higher ranks may remain empty. Passing `--skip-enrichment` skips it regardless of the key. In the output the `class` rank is carried from the upstream taxonomy, but `kingdom` and `phylum` are filled only by enrichment, so when it is skipped (no key or `--skip-enrichment`) they remain blank. A name that neither NCBI nor WORMS resolves keeps its blank higher ranks, and the count of unresolved names is reported with a `[WARN]`.

### 📄 Input: Sample Metadata CSV

One row per sample. `eventID`, `eventDate`, and `env_medium` are required; the rest are optional and validated only when present.

| Column | Required | Meaning | Example |
|---|---|---|---|
| `eventID` | yes | Sample identifier; must match the per-sample columns in the taxonomy table | `SPY221633_01` |
| `eventDate` | yes | Collection date, `yyyy`, `yyyy.mm`, or `yyyy.mm.dd` | `2023.06.15` |
| `decimalLatitude` | no | Latitude, validated to `[-90, 90]` | `-22.5678` |
| `decimalLongitude` | no | Longitude, validated to `[-180, 180]` | `17.1234` |
| `env_medium` | yes | Environment type; must be one of the five values that map to an ENVO term (see warning) | `water` |
| `samp_size` | no | Sample volume/size (legacy `volume` is auto-renamed) | `1L` |
| `depth` | no | Depth in meters | `0.5` |
| `size_frac` | no | Filter size fraction | `0.22um` |

> [!WARNING]
> `env_medium` accepts only `water`, `soil`, `river`, `marine`, and `sediment` (case-insensitive). Each maps to a standard term from ENVO, the Environment Ontology that GBIF uses to describe sample media (for example `water` and `river` both become `liquid water [ENVO_00002006]`, `marine` becomes `sea water [ENVO_00002149]`). Any other value raises and aborts the build, both at input validation and at the ENVO mapping step. This prevents silently mislabelling samples.

> [!WARNING]
> `eventDate` month and day must be zero-padded to two digits. `2023.06.05` is valid; `2023.6.5` is rejected.

Legacy column names are auto-renamed on input: `filter_code` to `eventID` in the taxonomy table, and `volume` to `samp_size` in sample metadata.

### 📄 Input: Project Metadata CSV

A single-row table describing the run. Required columns are `marker`, `recordedby`, `identificationRemarks`, and `identificationReferences`; the rest are optional at load time.

| Column | Required | Meaning | Example |
|---|---|---|---|
| `marker` | yes | Marker name; must exist in `primers_list.csv` | `teleo` |
| `recordedby` | yes | Data recorder / contributor | `J. Smith` |
| `identificationRemarks` | yes | Free-text method description (for example BLAST plus LCA, lowest-common-ancestor assignment over the top hits) | `BLAST + LCA` |
| `identificationReferences` | yes | Reference DOIs | `10.1038/nmeth.3869` |
| `seqmet` | no | Sequencing method | `MiSeq PE 2x150` |
| `otu_seq_comp_appr` | no | Sequence comparison / clustering approach | `SWARM d=1` |
| `otu_db` | no (load) | Reference database name | `CRABS MitoFish 2025` |
| `chimera_check` | no | Chimera-detection method (a chimera is an artefactual sequence joining two parent templates during PCR) | `UCHIME de novo` |

> [!WARNING]
> `otu_db` is optional at load time but is a required DarwinCore output field. If you leave it blank, the final required-field check fails and the write is aborted. Always supply an `otu_db` value (for example the reference database name) when building a real GBIF submission.

> [!WARNING]
> Headers are case-sensitive (for example `identificationReferences`, not `IdentificationReferences`), and the table must have exactly one data row.

<details>
<summary><b><a name="control-removal"></a>Control removal</b></summary>

Controls (blanks and negative/positive controls: wells with no biological sample, used to detect contamination) must never be published as real biodiversity records, so `create-gbif` drops their rows. It uses `manifest.classify_control` as the single source of truth, so it removes the full set of recognised controls (`blank`, `CNEG`, `CMET`, `CEXT`, `CPCR`, `water`, `EXT_NC`/`PCR_NC`, and mock/positive forms), not just a few patterns. An `eventID` that looks control-like but cannot be classified is kept and reported with a `[WARN]` rather than silently dropped.

</details>

## 📖 See also

- [configuration.md](configuration.md) for the `export` block and `pipeline.steps`.
- [pipeline-steps.md](pipeline-steps.md) for where the `export` step runs.
- [taxonomy-methods.md](taxonomy-methods.md) for the taxonomy tables that feed export.

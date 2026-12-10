# Pipeline Steps

How each SeeDNAP pipeline step works, which config keys drive it, and what it writes.

<img src="../media/divider.svg" width="100%" alt="">

SeeDNAP turns raw amplicon sequencing reads into a table of biological features per sample, assigns taxonomy, and exports the result for publication. A "feature" is one of two things depending on the path you choose: an OTU (Operational Taxonomic Unit, a cluster of similar sequences grouped at a chosen distance) from the SWARM path, or an ASV (Amplicon Sequence Variant, an exact denoised sequence) from the DADA2 path. Both are rows in an abundance table whose columns are samples.

The pipeline runs the stages listed in `pipeline.steps`, in order. A stage runs only if it is listed. Valid stages are `demultiplex`, `trim`, `dada2`, `swarm`, `taxonomy`, `clean`, `export`, `report`; `dada2` and `swarm` are mutually exclusive (you pick one feature path). The default `pipeline.steps` is `[trim, dada2, taxonomy, export, report]`.

<p align="center">
  <img src="../media/dataflow.svg" width="100%" alt="SeeDNAP data flow: raw FASTQ through trim, cluster, taxonomy, export, and report, with the artifact passed between each step">
</p>

Each step reads the previous step's outputs. The pipeline records progress in a state JSON, so a failed run can resume from the failed step with `--resume`.

Run `seednap validate config.yaml` before `run-pipeline`: it runs preflight checks (referenced files exist, taxonomy DB blocks resolve) and catches config errors before any compute starts. `run-pipeline` runs the same preflight automatically. To decode any error code shown by the pipeline, run `seednap explain <code>`.

See [configuration.md](configuration.md) for the full config reference and [cli-reference.md](cli-reference.md) for every command and flag.

## 🏷️ 0. Demultiplex (optional)

Tool: Cutadapt (tag generation + tag matching). Input: one multiplexed library FASTQ pair per library plus a sample-tag metadata CSV. Output: gzipped per-sample FASTQ pairs under `outputs/01_trim/{marker}/demux/samples/`, read by the trim step.

Multiplexing pools many samples into one sequencing run, each sample distinguished by a short tag (barcode) added during library prep. Demultiplexing reverses this: it reads the tag on each sequence and routes it to its sample. The ligation protocol generates per-sample tag files from the metadata, splits the library by tag, detects primers in both orientations, and realigns reads.

| Key | Type | Default | Meaning |
| --- | --- | --- | --- |
| `demultiplex.protocol` | `ligation` \| `standard` \| `none` | `none` | Demultiplexing protocol. Only `ligation` is implemented. |
| `demultiplex.metadata` | path | `None` | CSV mapping samples to ligation tags. Required for the ligation path. |
| `demultiplex.max_sample_failure_rate` | float | `0.5` | Abort the step if more than this fraction of samples fail. |
| `demultiplex.tags_agreement` | bool | `true` | Discard pairs whose R2 tag or read-through tag names a different sample than the R1 tag; pairs with no other tag found are kept (assigned by R1). |

Each sample is processed in its own `try`/`except`: one bad sample is logged and skipped, not fatal. If more than `demultiplex.max_sample_failure_rate` of samples fail, the step aborts so a broken library does not emit a mostly-empty output.

### Intermediate files and disk usage

Every FASTQ is gzipped, and each intermediate file is deleted as soon as the next stage has consumed it:

```text
01_trim/{marker}/demux/
  cutadapt_tags/{library}.fasta   tag files, written once for this marker's libraries   kept
  logs/                           Cutadapt reports, used by read tracking               kept
    {library}_demultiplex.txt       tag assignment of the whole library
    {sample}_primer_round{1,2}.txt  primer detection in each orientation
    {sample}_demux_counts.tsv       tag-assigned, tags agreement and per-orientation counts
  work/{library}/                 demultiplexed + primer-detection FASTQs               temporary
  samples/{sample}.R{1,2}.fastq.gz  per-sample reads, trim's input                      temporary
```

- A sample's demultiplexed and primer-detection FASTQs are deleted as soon as its realigned output is written; `work/` is removed when the step ends, including after a failure.
- Both orientations are merged by concatenating the gzip streams, with no decompression.
- `samples/` is deleted once `trim` has completed and been recorded in the run state, so an interrupted `trim` can still `--resume` from it.
- The whole `demux/` directory is cleared when the step starts, so a re-run cannot pick up stale samples or append to old Cutadapt reports.
- When the metadata has a `pcr_primer_forward` column, only this marker's rows are used: libraries, tag files and the sample list all come from rows matching the marker's forward primer. The same `eventID` can therefore appear once per marker, in different libraries or in one library pooling several markers. Reads carrying another marker's tag are left unassigned and discarded.
- An `eventID` with more than one row for this marker is rejected before any compute.

> [!WARNING]
> Listing `demultiplex` in `pipeline.steps` with any protocol other than `ligation` (including the default `none` and the unimplemented `standard`) is rejected at config load, before any step runs. If your reads already arrive as one FASTQ pair per sample (common for external collaborators), omit `demultiplex` from `pipeline.steps` so the pipeline starts at `trim`.

<details>
<summary><b>Ligation metadata CSV format</b></summary>

The ligation path requires `demultiplex.metadata`; a missing value raises at runtime. The CSV must have a header row with the columns `eventID` (sample id), `tag_demultiplex` (tag sequence), and `library` (library id). The loader auto-detects comma- or semicolon-separated files.

A lab `Corr_tags` file does not work as-is: it is headerless with column order `well;library;sample;project;marker;tagseq`, so convert it to a headered CSV first, mapping `eventID=sample`, `tag_demultiplex=tagseq`, `library=library`.

</details>

## ✂️ 1. Primer Trimming

Tool: Cutadapt (Martin, 2011). Input: paired-end FASTQ files (R1/R2). Output: trimmed FASTQ pairs in `outputs/01_trim/{marker}/`.

| Key | Type | Default | Meaning |
| --- | --- | --- | --- |
| `trimming.min_length` | int | `20` | Minimum read length after trimming (`-m`). |
| `trimming.max_error_rate` | float | `0.1` | Maximum error rate for primer matching (`-e`). |
| `trimming.overlap` | int | `3` | Minimum overlap for primer detection (`-O`). |
| `trimming.cores` | int | `1` | CPU cores for cutadapt (`-j`). |
| `trimming.discard_untrimmed` | bool | `True` | Discard reads whose 5' primer was not found (pass 1). |

Two-pass trimming handles both primer orientations. Pass 1 temporary files are deleted after pass 2. When `trimming.discard_untrimmed: true`, reads without a detected 5' primer are dropped in pass 1.

<details>
<summary><b>Two-pass algorithm (5' then 3')</b></summary>

**Pass 1 (5' end):** trim forward primer from R1 (`-g`) and reverse primer from R2 (`-G`).

```text
cutadapt -j {cores} -e {max_error_rate} -m {min_length} -O {overlap}
  -g {forward_primer} -G {reverse_primer}
  -o {R1_temp} -p {R2_temp}
  {R1_input} {R2_input}
```

**Pass 2 (3' end):** trim reverse-complement primers from the pass 1 output (`-a`/`-A`).

```text
cutadapt -j {cores} -e {max_error_rate} -m {min_length} -O {overlap}
  -a {rev_comp_reverse_primer} -A {rev_comp_forward_primer}
  -o {R1_output} -p {R2_output}
  {R1_temp} {R2_temp}
```

</details>

### Heavy read-loss warning

Right after trimming, the pipeline checks the run-level read loss (raw vs. trimmed, summed across samples). If trimming discarded more than `report.warn_step_loss_pct` of the reads, it logs a loud `[WARN]` immediately, before the long feature/taxonomy/export steps run, naming the likely cause and the fix:

- The classic cause is feeding **already-primer-trimmed** FASTQs into the default `discard_untrimmed: true` path. cutadapt finds no primer to remove and discards nearly every read, leaving a tiny `nb_reads`. The fix is to set `trimming.discard_untrimmed: false` and re-run.
- A genuinely low yield (off-target amplification, a primer mismatch) is also flagged, so the warning is not misread; check the configured primers, `trimming.max_error_rate`, and `trimming.min_length`.

The per-sample read-tracking report (see step 4) still records retention for every sample; this warning just surfaces a catastrophic, fixable loss early.

### File naming

The trimmer detects inputs in both `.R1.fastq` and `_R1.fastq` conventions (plus `_R1_001.fastq` and `.gz` variants). Trimmed outputs are always written gzipped, as `{sample}.R1.fastq.gz` / `{sample}.R2.fastq.gz`; the pass-1 temporary files are gzipped too.

## 🧬 2. Cluster: pick a feature path

Step 2 turns trimmed reads into features. Pick exactly one path (they are mutually exclusive): SWARM clusters reads into OTUs (2a), DADA2 denoises them into ASVs (2b).

<p align="center">
  <img src="../media/feature-paths.svg" width="100%" alt="SWARM (OTUs) versus DADA2 (ASVs) feature paths, side by side">
</p>

## 🧬 2a. SWARM OTU clustering

Tools: VSEARCH (Rognes et al., 2016), SWARM (Mahe et al., 2015). Input: trimmed FASTQ pairs from `outputs/01_trim/{marker}/`. Output: OTU table and representative sequences in `outputs/02_swarm/{marker}/`.

This is the OTU path: it merges, dereplicates, and clusters sequences that differ by at most a small distance into OTUs, each represented by one sequence. Use either this or DADA2 (2b), not both.

| Key | Type | Default | Meaning |
| --- | --- | --- | --- |
| `swarm.merge.fastq_maxdiffs` | int | `10` | Max differences in the overlap region when merging pairs. |
| `swarm.merge.fastq_minovlen` | int | `10` | Min overlap length for merging. |
| `swarm.merge.allow_stagger` | bool | `True` | Allow merging staggered reads (`--fastq_allowmergestagger`). |
| `swarm.clustering.d` | int | `1` | Clustering distance threshold. |
| `swarm.clustering.fastidious` | bool | `True` | Refine singletons (fastidious mode). |
| `swarm.clustering.boundary` | int | `3` | Min mass for large OTUs in fastidious mode. |
| `swarm.clustering.threads` | int | `4` | SWARM threads. |
| `swarm.chimera.method` | `denovo` \| `none` | `denovo` | De novo chimera detection, or skip it. |
| `swarm.min_sequence_length` | int | `20` | Min merged sequence length. |

> [!WARNING]
> SWARM's fastidious mode requires `swarm.clustering.d = 1`. With `fastidious: true` and `d > 1`, SWARM exits non-zero and the runner reports a config-mismatch error. Either set `d = 1` or set `fastidious: false`. Run `seednap explain <code>` on the reported error code for the full fix.

<details>
<summary><b>The 7-step SWARM workflow</b></summary>

**Step 1: merge paired-end reads** (per sample).

```text
vsearch --fastq_mergepairs {R1} --reverse {R2}
  --fastqout {merged}
  --fastq_maxdiffs {swarm.merge.fastq_maxdiffs}
  --fastq_minovlen {swarm.merge.fastq_minovlen}
  --fastq_minmergelen {swarm.min_sequence_length}
  --fastq_maxns 0
  [--fastq_allowmergestagger]   # when swarm.merge.allow_stagger
```

`--fastq_maxns 0` drops reads with ambiguous N bases, which SWARM cannot process. Empty merged files are detected and skipped with a warning; these are common for negative controls (no-template "blank" samples carried through extraction and PCR to detect contamination), which by design should yield few or no reads.

**Step 2: per-sample dereplication.**

```text
vsearch --fastx_uniques {merged} --fastaout {dereplicated}
  --sizeout --fasta_width 0 --minuniquesize 1 --relabel_sha1
```

SHA1 relabeling gives identical sequences the same ID across samples. For vsearch < 2.28, `--derep_fulllength` is used instead of `--fastx_uniques`.

**Step 3: global dereplication.** All per-sample FASTAs are concatenated, then globally dereplicated with `--sizein` to sum abundances.

**Step 4: SWARM clustering.**

```text
swarm {input} -d {swarm.clustering.d} -t {swarm.clustering.threads}
  --usearch-abundance
  --internal-structure {struct}
  -s {stats} --seeds {representatives} -o {swarm}
  [--fastidious --boundary {swarm.clustering.boundary}]   # when fastidious
```

**Step 5: sort representatives by abundance.**

```text
vsearch --sortbysize {representatives} --output {sorted} --fasta_width 0
```

**Step 6: de novo chimera detection** (only when `swarm.chimera.method: denovo`, the default; `none` skips it). A chimera is an artefactual sequence formed when an incomplete PCR product prims onto an unrelated template, joining two parent sequences into one false variant; left in, it inflates diversity with species that never existed. "De novo" means chimeras are detected from the data itself (a sequence is flagged when it can be reconstructed from two more abundant sequences in the same run), with no external reference.

```text
vsearch --uchime_denovo {sorted} --uchimeout {uchime}
```

**Step 7: build the OTU table.** Parses cluster membership, per-sample abundances, and chimera status into:

- `otu_table_full.csv`: complete OTU table with metadata (OTU ID, total reads, chimera status, per-sample counts).
- `otu_table.csv`: abundance matrix (sequences x samples), chimeric OTUs removed.
- `query.fasta`: non-chimeric representative sequences for taxonomy.

</details>

## 🧬 2b. DADA2 ASV processing

Tool: DADA2 (Callahan et al., 2016) via R. Input: trimmed FASTQ pairs. Output: ASV table and sequences in `outputs/02_dada2/{marker}/`.

This is the ASV path: instead of clustering, DADA2 models per-run sequencing error and resolves exact sequence variants down to single-nucleotide differences. ASVs are reproducible across datasets (an exact sequence is the same everywhere); OTUs depend on the clustering threshold. Use either this or SWARM (2a), not both.

| Key | Type | Default | Meaning |
| --- | --- | --- | --- |
| `dada2.filter.max_ee` | float | `2.0` | Max expected errors (`maxEE`). |
| `dada2.filter.trunc_q` | int | `11` | Truncate reads at the first base with quality <= this (`truncQ`). |
| `dada2.filter.max_n` | int | `0` | Max N bases allowed (`maxN`). |
| `dada2.filter.rm_phix` | bool | `True` | Remove PhiX reads. |
| `dada2.filter.min_len` | int \| null | `None` | Min read length (optional). |
| `dada2.filter.max_len` | int \| null | `None` | Max read length (optional). |
| `dada2.merge.min_overlap` | int | `20` | Min overlap for merging pairs. |
| `dada2.merge.max_mismatch` | int | `0` | Max mismatches in the overlap region. |
| `dada2.chimera.method` | `consensus` \| `pooled` \| `none` | `consensus` | De novo chimera detection mode (or skip). |
| `dada2.pool` | bool | `False` | Denoise all samples together instead of one by one (more sensitive to rare variants, slower; see below). |
| `dada2.multithread` | bool | `True` | Use multithreading. |
| `dada2.collect_metrics` | bool | `True` | Write ASV summary stats (DADA2 path only). |
| `dada2.per_library` | bool | `False` | Learn error models per sequencing library, then merge (see below). |

The algorithm runs in six stages:

1. **Quality filtering:** filter by expected errors (`max_ee`), truncation quality (`trunc_q`), max N bases (`max_n`), optional length bounds, and PhiX removal (`rm_phix`).
2. **Error learning:** learn error rates from the data.
3. **Denoising:** infer exact ASVs per sample.
4. **Merging:** merge pairs with `min_overlap` / `max_mismatch`.
5. **Chimera removal:** de novo detection per `chimera.method` (`consensus` or `pooled`; `none` skips).
6. **ASV table:** sequence table with per-sample counts.

When `dada2.collect_metrics: true` (default), ASV summary statistics are written to `outputs/02_dada2/{marker}/metrics/metrics.json` and `metrics.csv`. This is the DADA2 path only; per-step read counts live in the run report, not here.

<details>
<summary><b>DADA2 per-library error models</b></summary>

DADA2 learns an error model (how often each base is misread, by quality score) and uses it to tell real sequences from sequencing errors. Error profiles differ between sequencing runs, so for a dataset spanning several libraries/runs one model averaged over all of them fits none of them well.

The `dada2.per_library` key (default `false`) controls this:

- **`false` (default):** one error model is learned from all samples together.
- **`true`:** samples are grouped by library. Each library gets its own error model and is denoised and merged on its own. The per-library tables are then merged and identical ASVs collapsed (`mergeSequenceTables` + `collapseNoMismatch`), so the output is a single ASV table with every sample. With a single library this is a no-op.

To turn it on, set it in the marker config:

```yaml
dada2:
  per_library: true
```

**Where the sample-to-library grouping comes from**, first match wins:

1. A `library` (or `seq_run_id`) column in `report.sample_metadata` (field CSV).
2. The `library` column of `demultiplex.metadata` (lab CSV), for samples the field CSV does not group. If the lab CSV is the only metadata configured, it is used on its own.
3. The subfolders of `paths.raw_data`, when neither CSV has a library column (no metadata at all, or a field CSV set only for the report). This needs no FASTQs at the top level and one folder per library holding already-demultiplexed per-sample reads, for example `raw_data/LIB_A/S1_R1.fastq.gz`. The folder name is the library. A sample name found in two folders cancels the folder grouping (single-batch with a `[WARN]`).

A library column in the metadata always wins over the folders.

**Lab CSVs shared by several markers:** when a CSV has a `pcr_primer_forward` column, only the rows whose primer matches this marker's forward primer are used, as in the demultiplex step. The same `eventID` can therefore be in library A for one marker and library B for another. Without that column every row is used, and an `eventID` listed in two libraries gets a `[WARN]` (the last row wins).

If no grouping source is found, or the grouping has only one library, DADA2 logs a `[WARN]` and runs the standard single-batch path. The map actually used is written to `outputs/02_dada2/{marker}/library_map.csv`.

The `eventID`s in the metadata must match the sample file names, otherwise DADA2 stops and lists the samples missing from the map.

**SWARM** has no per-library mode. All samples of the marker are dereplicated and clustered together, whatever library they came from, so every library of the same primer ends up in one OTU table.

</details>

<details>
<summary><b>What <code>dada2.pool</code> does</b></summary>

By default (`pool: false`) DADA2 denoises each sample on its own. A sequence is kept as a real variant only if the reads **of that sample** support it, so a variant present at a few reads in many samples can be dropped as noise in each of them.

With `pool: true`, the reads of all samples are denoised together. A rare variant spread over several samples is then detected, which matters for rare taxa. The cost is a much longer run and more memory, and on large datasets it can become impractical.

With `per_library: true`, pooling happens inside each library only: samples of one library are pooled together, never across libraries (each library keeps its own error model).

This is unrelated to `chimera.method: pooled`, which only changes how chimeras are detected.

</details>

## 🔬 3. Taxonomic assignment

Input: representative sequences (`query.fasta`) and an abundance table (`otu_table.csv` from SWARM, or `seqtab_clean_t.csv` from DADA2). Output: a taxonomy CSV in `outputs/03_taxo/{marker}/` and a final table `outputs/{marker}_{token}.csv`.

The final-table token depends on the method: `blast`, `ecotag`, or `dada2RDP` for the DADA2 RDP classifier (for example `teleo_dada2RDP.csv`). The taxonomy table uses the token `dada2RDP` for the DADA2 method, but the cleaned and long-format tables (sections 3b and 4) use the raw `taxonomy.method` enum value `dada2`. So the DADA2 cleaned table is `{marker}_dada2_cleaned.csv`, not `{marker}_dada2RDP_cleaned.csv`.

All three methods (BLAST, DADA2 RDP, ecotag) share a post-processor (`seednap.utils.taxonomy.link_taxonomy_with_abundance`), so the output schema is identical regardless of method: same columns, same cascade-null semantics for missing ranks, and the same `is_contaminant_candidate` column when `taxonomy.contaminants` is set. The DADA2 RDP path takes the query FASTA explicitly and works on either DADA2 ASVs or SWARM OTUs; they do not require a `seqtab_clean.rds`.

### BLAST tuning keys

| Key | Type | Default | Meaning |
| --- | --- | --- | --- |
| `taxonomy.databases.blast.perc_identity` | float | `80.0` | Minimum percent identity passed to blastn. |
| `taxonomy.databases.blast.qcov_hsp_perc` | float | `80.0` | Minimum query coverage per HSP. |
| `taxonomy.databases.blast.evalue` | float | `1e-25` | Maximum e-value. |
| `taxonomy.databases.blast.max_target_seqs` | int | `5` | Maximum target sequences per query. |
| `taxonomy.databases.blast.task` | `megablast` \| `blastn` \| `dc-megablast` \| `blastn-short` | `megablast` | blastn task type. |
| `taxonomy.databases.blast.lca_algorithm` | `cascade` \| `collapsed_taxonomy` \| `fishbase_tiered` | `cascade` | LCA resolver for multi-hit ambiguity. |

### BLAST LCA resolvers

A query sequence often matches several reference sequences from different species about equally well. Rather than pick one arbitrarily, the BLAST method assigns the LCA (Lowest Common Ancestor): the most specific taxonomic rank shared by all the credible hits. If hits span two genera in the same family, the assignment backs off to that family. The BLAST method resolves this multi-hit ambiguity with one of three header-based, offline LCA resolvers (they read the lineage from the reference FASTA headers, so they need no NCBI taxid database), selected by `taxonomy.databases.blast.lca_algorithm`:

- `cascade` (default): keeps the MEGAN-LR top-bitscore band (`top_bitscore_pct`, default 10) with a percent-identity floor (`lca_pident_delta`, default 1), then applies per-rank identity thresholds (`threshold_species` 99 / `threshold_genus` 96 / `threshold_family` 90 / `threshold_order` 80 / `threshold_class` 70).
- `collapsed_taxonomy`: the eDNAFlow/OceanOmics %identity-window collapse. Hits within `lca_diff` (default 1) percent-identity points of the best hit, above a hard `lca_pid` floor (default 90), collapse to their LCA. It reads the CRABS lineage from the FASTA headers, needs no NCBI taxids/taxdump, and does not apply cascade's per-rank thresholds.
- `fishbase_tiered`: reserved and not yet implemented; selecting it raises `NotImplementedError` at runtime. Use `cascade` or `collapsed_taxonomy`.

See [taxonomy-methods.md](taxonomy-methods.md) for full method descriptions and threshold semantics.

## 🧹 3b. Decontamination (optional)

Tool: built-in. Input: the final taxonomy table from step 3 (`{marker}_{token}.csv`, e.g. `teleo_dada2RDP.csv`). Output: a cleaned table `outputs/{marker}_{taxonomy.method}_cleaned.csv` (note the cleaned table uses the raw `taxonomy.method` value, so the DADA2 cleaned table is `{marker}_dada2_cleaned.csv`; see section 3) and a per-sample `cleaning_report.csv` in the report directory.

| Key | Type | Default | Meaning |
| --- | --- | --- | --- |
| `cleaning.mode` | `flag` \| `subtract` | `flag` | `flag` annotates control OTUs/ASVs without changing counts; `subtract` removes control reads. |

Runs only when `clean` is in `pipeline.steps` (after a feature step, typically between `taxonomy` and `export`). It decontaminates the table against its negative controls.

Decontamination is presence-based and operates at the OTU/ASV level: any feature that has at least one read in an applicable negative control is treated as contamination in the samples that control covers. Which samples a control covers depends on its type:

- an extraction blank (taken through DNA extraction alongside one batch of samples) cleans only the samples sharing its `extraction_ID`;
- a PCR blank (a no-template control added at the PCR step, carrying no `extraction_ID`) cleans the whole dataset.

Control identity (extraction blank vs PCR blank, and each sample's extraction batch) is read from the FAIRe sample manifest, so controls do not need to be named by convention. The manifest is built from the CSV at `report.sample_metadata`; a control column present in the abundance table but missing from the manifest is classified by name as a fallback and a `[WARN]` is emitted naming it.

Regardless of mode, the cleaned table gains a per-feature boolean column `in_negative_control` (True if the OTU/ASV appears in any negative control), and both modes write a per-sample `cleaning_report.csv` (`reads_before`, `reads_after`, `n_otus_removed`, `n_reads_removed`, `driving_controls`).

`cleaning.mode` defaults to `flag`, which adds the `in_negative_control` annotation without changing any counts.

> [!WARNING]
> `subtract` zeroes a flagged feature's reads in the samples its driving control covers (extraction blanks clean their own extraction batch; PCR blanks clean the whole dataset). Subtraction is high-consequence and stays opt-in.

The step needs `report.sample_metadata` set: that CSV is the control-identity source. If `report.sample_metadata` is unset, or the table has no negative-control column, or building the manifest fails, the step is skipped with a `[WARN]` and export falls back to the uncleaned table. It never fails the run over a cleaning problem.

The same logic is available standalone on any abundance table:

```bash
seednap clean {abundance_csv} {field_metadata_csv} {output_csv} \
  [--mode flag|subtract] [--project-metadata PATH] [--id-col COL] [--report PATH]
```

## 📤 4. Long-format export

Tool: built-in formatter. Input: the taxonomy CSV from step 3 (cleaned table preferred when section 3b produced one). Output: a long-format CSV `outputs/{marker}_{taxonomy.method}_long.csv`; downstream, a DarwinCore occurrence CSV via `seednap create-gbif`. DarwinCore is the GBIF (Global Biodiversity Information Facility) standard for biodiversity occurrence records: one row per "this taxon was observed at this place and time", with standardized column names (`occurrenceID`, `eventID`, `scientificName`, and so on).

| Key | Type | Default | Meaning |
| --- | --- | --- | --- |
| `export.long.add_rank` | bool | `True` | Add a `rank` column (species/genus/family/higher). |
| `export.long.add_taxon` | bool | `True` | Add a `taxon` column (lowest available name). |

The `export` step transforms the wide-format taxonomy table (one row per OTU/ASV, one column per sample) into long format (one row per sample-feature observation), keyed by `eventID` (the per-sample identifier). Zero-count observations are dropped. The marker contaminant flag `is_contaminant_candidate` is carried through so the downstream DarwinCore output can surface it as `contamination_flag`.

The DarwinCore occurrence CSV (the GBIF-ready file) is produced afterwards by the standalone `seednap create-gbif` command. It joins the long table to a per-sample metadata CSV (locations, dates, environment) on `eventID`. Because R's `make.names()` rewrites the dashed canonical eventID (`A-1-2`) into a dotted form (`A.1.2`) in some legacy tables, the join matches on a separator-normalized key so dot/dash differences still line up. If after normalization no occurrence eventID matches any metadata eventID, `create-gbif` raises (rather than silently writing rows with blank location, date, and `env_medium`); if only some fail to match, it emits a `[WARN]` naming the unmatched eventIDs.

See [export.md](export.md) for the full DarwinCore publishing workflow.

## 📊 5. Run report

Tool: built-in. Input: Cutadapt logs, the cluster output (SWARM `otu_table` or DADA2 `track_reads.csv`), and, for the HTML report, the taxonomy table, the SWARM `otu_table_full.csv`, the run state JSON, and optional dataset metadata. Output: `read_tracking.{csv,txt}`, `step_summary.csv`, `demux_summary.csv` (only after ligation demultiplexing), and `report.html` under the report directory (default `outputs/04_report/{marker}/`, configurable via `report.output_dir`).

| Key | Type | Default | Meaning |
| --- | --- | --- | --- |
| `report.html_report` | bool | `True` | Generate the self-contained HTML report. Set `false` to write only the read-tracking table and step summary. |
| `report.output_dir` | path \| null | `None` | Base directory for report artifacts; a per-marker subdir is created inside. Defaults to `<paths.output>/04_report`. |
| `report.warn_below_retention_pct` | float | `30.0` | Warn for samples whose final non-chimeric reads fall below this % of raw reads. |
| `report.warn_step_loss_pct` | float | `70.0` | Warn when a single step drops more than this % of a sample's reads. |
| `report.sample_metadata` | path \| null | `None` | Per-sample field metadata CSV for the report's provenance section. |
| `report.project_metadata` | path \| null | `None` | Project metadata CSV for the report's Dataset section. |

This step runs when `report` is in `pipeline.steps` (it is in the default steps). It always writes the read-tracking table and step summary; `report.html_report: false` skips just the HTML document.

The read-tracking table records per-sample read/sequence counts at each step (`raw -> trimmed -> clustered` for SWARM; `raw -> trimmed -> filtered -> denoised -> merged -> nonchim` for DADA2) with a `% retained` column. After ligation demultiplexing, the chain starts at `tag_assigned` (read pairs assigned to the sample by its tag), then `tags_agreed` (when the tags agreement check ran) and `primer_found` (pairs carrying the primers in either orientation) before `trimmed`; `orient_fwd`, `orient_rev` and `pct_R1_fwd_primer` report the two orientations and check the re-orientation. The table also emits data-loss warnings against `report.warn_below_retention_pct` and `report.warn_step_loss_pct`. Counts that cannot be measured are recorded as `NA`, never a silent `0`: this is a deliberate correctness guarantee, since a silent zero would look like real data loss.

The HTML report is a single self-contained file with dataset provenance, the read-tracking funnel and per-sample retention, a taxonomy headline (assignment rate per rank, top taxa), feature QC (chimeras, length), a control/contamination check, the run timeline, and the full console run log colorized by level.

Both outputs can be regenerated from existing outputs with `seednap report MARKER [--html]`.

See [reporting.md](reporting.md) for full details.

## 📂 Output directory structure

<p align="center">
  <img src="../media/output-tree.svg" width="100%" alt="SeeDNAP run output directory tree: per-step folders (01_trim, 02_swarm/02_dada2, 03_taxo, 04_report) and the final tables">
</p>

The final taxonomy table uses `dada2RDP` for the DADA2 method, but the `_cleaned.csv` and `_long.csv` tables use the raw `taxonomy.method` value `dada2` (see section 3).

For a worked example of these outputs (read tracking, OTU table, taxonomy table, and the FAIRe sample manifest, with trimmed sample rows), see [example-outputs/](example-outputs/).

## 🔁 State management and resume

The pipeline saves state to `.{marker}_state.json` in the output directory after each step. To resume a failed run:

```bash
seednap run-pipeline config.yaml --resume
```

Completed steps are skipped, failed steps are retried, and outputs from completed steps are passed forward automatically.

<details>
<summary><b>Reproducibility: every run rebuilds from its own outputs</b></summary>

Each run is reconstructable from its outputs:

- The state JSON records the `seednap_version` that wrote it. On `--resume`, if the running version differs from (or predates) the stored one, a `[WARN]` is logged because the already-completed steps were produced by a different version.
- The effective merged config (your marker YAML layered over the built-in defaults) is snapshotted to `.{marker}_config.snapshot.yaml` in the output directory at the start of every run, and its path is recorded in the state JSON. The snapshot, not the original YAML, is the authoritative record of what the run actually used.
- The R scripts for DADA2 ship inside the installed package (`seednap/scripts/`), so a run uses the scripts bundled with that `seednap` version rather than whatever happens to sit in the working directory.

</details>

## 📖 See also

- [configuration.md](configuration.md): full config key reference.
- [cli-reference.md](cli-reference.md): every command and flag.
- [taxonomy-methods.md](taxonomy-methods.md): taxonomy methods and thresholds.
- [reporting.md](reporting.md): run report details.
- [export.md](export.md): DarwinCore publishing workflow.

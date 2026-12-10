# DADA2 ASV pipeline, invoked as a black box from dada2_runner.py.
#
# Arguments (15 positional, parsed below): marker, input_dir, output_dir,
# max_ee, trunc_q, min_overlap, max_n, rm_phix, multithread, chimera_method,
# max_mismatch, pool, min_len, max_len, library_map.
#
# Two execution modes:
#   - Single batch (default): one error model is learned across all samples,
#     then samples are denoised and merged (per-sample, or pooled if pool=TRUE).
#   - DADA2-by-library: when library_map groups samples into >= 2 libraries,
#     error models are learned per library and the per-library tables merged
#     (pool=TRUE then pools samples within each library, never across libraries).
#
# Output files written into output_dir/02_dada2/<marker>/:
#   seqtab.rds, seqtab_clean.csv, seqtab_clean.rds, seqtab_clean_t.csv,
#   track_reads.csv (per-sample read counts per step),
#   feature_counts.csv (run-level ASV counts at merge/nonchim stages),
#   feature_counts_per_sample.csv (per-sample ASV counts at the same stages),
#   corresp_seq.csv (ASV id -> sequence), query.fasta (for ecotag/blast),
#   plus per-sample QC PNGs under the QC/ subdir.
options(bitmapType = "cairo")

suppressMessages(suppressWarnings({
  library(dada2); packageVersion("dada2")
  library(Biostrings)
  library(parallel)
  library(dplyr)
  library(patchwork)
  library(ggplot2)
}))

print("[INFO] Start DADA2 processing.")

# Get the arguments
args <- commandArgs(T)

if (length(args) < 1) {
  stop("Please provide marker argument.")
}

marker <- args[1]
input_dir <- if (length(args) >= 2) args[2] else file.path("outputs", "01_trim", marker)
output_dir <- if (length(args) >= 3) args[3] else "outputs"
max_ee <- if (length(args) >= 4) as.numeric(args[4]) else 2
trunc_q <- if (length(args) >= 5) as.integer(args[5]) else 2
min_overlap <- if (length(args) >= 6) as.integer(args[6]) else 20
max_n <- if (length(args) >= 7) as.integer(args[7]) else 0
rm_phix <- if (length(args) >= 8) as.logical(args[8]) else TRUE
multithread <- if (length(args) >= 9) as.logical(args[9]) else TRUE
chimera_method <- if (length(args) >= 10) args[10] else "consensus"
max_mismatch <- if (length(args) >= 11) as.integer(args[11]) else 0
pool <- if (length(args) >= 12) as.logical(args[12]) else FALSE
min_len <- if (length(args) >= 13) as.integer(args[13]) else 0
max_len <- if (length(args) >= 14) as.integer(args[14]) else 0
# Optional sample_name,library CSV for DADA2-by-library. Empty/"NA" -> standard single batch.
library_map <- if (length(args) >= 15) args[15] else ""

marker_dir <- file.path(output_dir, "02_dada2", marker)
qc_dir <- file.path(marker_dir, "QC")

# ---------------------------------- # 
# FUNCTIONS 

# Convert df to fasta file
df_to_fasta <- function(file, output_file_path){
  fa <- character(2 * nrow(file))
  fa[c(TRUE, FALSE)] = sprintf(">%s", file[,1])
  fa[c(FALSE, TRUE)] = as.character(file[,2])
  writeLines(fa, output_file_path)
}

# Extract the sample name from a ".../<sample>.R[12].fastq" path: strip the
# directory and everything from the ".R1"/".R2" token onward. Used to name the
# QC PNGs; sample-name extraction elsewhere strips the read-suffix the same way.
extract_pattern_samplename <- function(input_string) {
  sub(".*/([^/]+)\\.[Rr][12].*", "\\1", input_string)
}

# Number of reads represented by a dada/merger object (DADA2 'track' idiom)
getN <- function(x) sum(getUniques(x))

# END of FUNCTIONS
# ------------------------------ #

# Create directory
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

# File parsing
pathFR <- input_dir
filtpathFR <- file.path(pathFR, "filtered") # Filtered forward files go into the pathF/filtered/ subdirectory
dir.create(filtpathFR, recursive = TRUE, showWarnings = FALSE)
fastqFs <- sort(list.files(pathFR, pattern="R1.fastq"))
fastqRs <- sort(list.files(pathFR, pattern="R2.fastq"))
if(length(fastqFs) == 0) stop(paste0("No R1 FASTQ files found in: ", pathFR))
if(length(fastqRs) == 0) stop(paste0("No R2 FASTQ files found in: ", pathFR))
if(length(fastqFs) != length(fastqRs)) stop("Forward and reverse files do not match.")

# Explore quality 
fnFs <- sort(list.files(pathFR, pattern="R1.fastq", full.names = TRUE))
fnRs <- sort(list.files(pathFR, pattern="R2.fastq", full.names = TRUE))
# Extract sample names. The trim step writes "<sample>.R1.fastq" (dot-delimited,
# uncompressed). Strip the read-suffix token rather than splitting on the first
# "." so sample names that themselves contain "." are not truncated or collided.
sample.names <- sub("\\.[Rr][12]\\.fastq.*$", "", basename(fnFs))

# Check if file is not empty
valid_indices <- which(file.exists(fnFs) & file.exists(fnRs) & file.info(fnFs)$size > 0 & file.info(fnRs)$size > 0)

# Generate QC images
invisible(mclapply(valid_indices, function(i) {
  name_sample <- extract_pattern_samplename(fnFs[i])
  
  # Try-catch to avoid errors stopping the loop
  p_f <- try(plotQualityProfile(fnFs[i]), silent = TRUE)
  p_r <- try(plotQualityProfile(fnRs[i]), silent = TRUE)
  
  # Check if plots were generated successfully
  if (!inherits(p_f, "try-error") & !inherits(p_r, "try-error")) {
    p_i <- p_f + p_r
    png(file.path(qc_dir, paste0(name_sample, "_dada2QC.png")), width = 700, height = 700)
    print(p_f + p_r)
    dev.off()
  } else {
    message("Skipping ", name_sample, " due to an issue with plotQualityProfile.")
  }
}, mc.cores = max(1, detectCores() - 2)))

# Filter
# Build filterAndTrim arguments
filter_args <- list(
  fwd=file.path(pathFR, fastqFs), filt=file.path(filtpathFR, fastqFs),
  rev=file.path(pathFR, fastqRs), filt.rev=file.path(filtpathFR, fastqRs),
  maxEE=max_ee, truncQ=trunc_q, maxN=max_n, rm.phix=rm_phix,
  compress=TRUE, verbose=TRUE, multithread=multithread  # gzip the filtered reads
)
if (min_len > 0) filter_args$minLen <- min_len
if (max_len > 0) filter_args$maxLen <- max_len
# Capture the per-file [reads.in, reads.out] matrix for the read-tracking table.
# Assigning the return value does not change filterAndTrim's side effects.
out <- do.call(filterAndTrim, filter_args)

# Generate QC images - after filtering
invisible(mclapply(seq_along(paste0(filtpathFR, "/", fastqFs)), function(i) {
  name_sample <- extract_pattern_samplename(paste0(filtpathFR, "/", fastqFs)[i])
  
  # Try-catch to avoid errors stopping the loop
  p_f <- try(plotQualityProfile(paste0(filtpathFR, "/", fastqFs)[i]), silent = TRUE)
  p_r <- try(plotQualityProfile(paste0(filtpathFR, "/", fastqRs)[i]), silent = TRUE)
  
  # Check if plots were generated successfully
  if (!inherits(p_f, "try-error") & !inherits(p_r, "try-error")) {
    p_i <- p_f + p_r
    png(file.path(qc_dir, paste0(name_sample, "_cleaned_dada2QC.png")), width = 700, height = 700)
    print(p_f + p_r)
    invisible(dev.off())
  } else {
    message("Skipping ", name_sample, " due to an issue with plotQualityProfile.")
  }
}, mc.cores = max(1, detectCores() - 2)))

# FIltered reads
filtFs <- list.files(filtpathFR, pattern="R1.fastq", full.names = TRUE)
filtRs <- list.files(filtpathFR, pattern="R2.fastq", full.names = TRUE)
sample.names <- sub("\\.[Rr][12]\\.fastq.*$", "", basename(filtFs)) # filename = samplename.R1.fastq; strip read-suffix, not first dot
sample.namesR <- sub("\\.[Rr][12]\\.fastq.*$", "", basename(filtRs)) # filename = samplename.R2.fastq; strip read-suffix, not first dot
if(!identical(sample.names, sample.namesR)) stop("Forward and reverse files do not match.")
names(filtFs) <- sample.names
names(filtRs) <- sample.names

# DADA2-by-library: error models are sequencing-run-specific. When a sample->library map
# groups the samples into >= 2 libraries, learn errors per library, denoise+merge within
# each, then merge the per-library tables and collapse identical sequences. With 0/1 library
# the standard single-batch path runs verbatim below (byte-identical to before). Reading the
# map consumes no RNG, so set.seed(100) in the standard branch is unaffected.
use_per_library <- FALSE
libs_for_samples <- NULL
if (nzchar(library_map) && tolower(library_map) != "na" && file.exists(library_map)) {
  lm <- read.csv(library_map, stringsAsFactors = FALSE)
  if (!all(c("sample", "library") %in% colnames(lm))) {
    stop(paste("library_map must have 'sample,library' columns:", library_map))
  }
  sample_lib <- setNames(as.character(lm$library), as.character(lm$sample))
  libs_for_samples <- sample_lib[sample.names]
  missing <- sample.names[is.na(libs_for_samples) | libs_for_samples == ""]
  if (length(missing) > 0) {
    stop(paste("DADA2-by-library: samples absent from the library map (no silent zero-fill):",
               paste(missing, collapse = ", ")))
  }
  n_lib <- length(unique(libs_for_samples))
  if (n_lib >= 2) {
    use_per_library <- TRUE
    cat("[INFO] DADA2-by-library:", n_lib, "libraries across",
        length(sample.names), "samples\n")
  } else {
    cat("[WARN] dada2: per_library set but only", n_lib,
        "library among the samples; standard single-batch path used\n")
  }
}

if (use_per_library) {
  mergers <- list()
  denoisedF <- numeric(0)
  seqtabs <- list()
  for (lib in unique(libs_for_samples)) {
    lib_samples <- sample.names[libs_for_samples == lib]
    cat("  library", lib, "->", length(lib_samples), "samples\n")
    set.seed(100)  # per library, so a single-library run matches the standard path
    lf <- filtFs[lib_samples]; lr <- filtRs[lib_samples]
    eF <- learnErrors(lf, nbases = 1e8, multithread = multithread)
    eR <- learnErrors(lr, nbases = 1e8, multithread = multithread)
    if (pool) {
      # Pooled within this library only: libraries keep their own error model.
      ddFs <- dada(lf, err = eF, multithread = multithread, pool = TRUE)
      ddRs <- dada(lr, err = eR, multithread = multithread, pool = TRUE)
      lib_mergers <- mergePairs(ddFs, lf, ddRs, lr,
                                minOverlap = min_overlap, maxMismatch = max_mismatch)
      # A one-sample library returns bare objects, not lists. Name by position (the
      # sequence-table rows take these names), not by whatever names dada() assigned.
      if (length(lib_samples) == 1) {
        lib_mergers <- list(lib_mergers); ddFs <- list(ddFs)
      }
      names(lib_mergers) <- lib_samples
      for (i in seq_along(lib_samples)) denoisedF[[lib_samples[i]]] <- getN(ddFs[[i]])
    } else {
      lib_mergers <- vector("list", length(lib_samples)); names(lib_mergers) <- lib_samples
      for (sam in lib_samples) {
        derepF <- derepFastq(lf[[sam]]); ddF <- dada(derepF, err = eF, multithread = multithread)
        derepR <- derepFastq(lr[[sam]]); ddR <- dada(derepR, err = eR, multithread = multithread)
        lib_mergers[[sam]] <- mergePairs(ddF, derepF, ddR, derepR,
                                         minOverlap = min_overlap, maxMismatch = max_mismatch)
        denoisedF[[sam]] <- getN(ddF)
      }
    }
    seqtabs[[lib]] <- makeSequenceTable(lib_mergers)
    mergers <- c(mergers, lib_mergers)
  }
  # Merge the per-library tables and collapse sequences identical up to shift/length.
  merged_tab <- if (length(seqtabs) > 1) mergeSequenceTables(tables = seqtabs) else seqtabs[[1]]
  seqtab <- collapseNoMismatch(merged_tab)
} else {
  set.seed(100)
  # Learn forward error rates
  errF <- learnErrors(filtFs, nbases=1e8, multithread=multithread)
  # Learn reverse error rates
  errR <- learnErrors(filtRs, nbases=1e8, multithread=multithread)
  # Sample inference and merger of paired-end reads
  if (pool) {
    # Pooled mode: run dada on all samples together
    cat("Running DADA2 in pooled mode\n")
    dadaFs <- dada(filtFs, err=errF, multithread=multithread, pool=TRUE)
    dadaRs <- dada(filtRs, err=errR, multithread=multithread, pool=TRUE)
    mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs,
                          minOverlap=min_overlap, maxMismatch=max_mismatch)
  } else {
    # Per-sample mode (default)
    mergers <- vector("list", length(sample.names))
    names(mergers) <- sample.names
    # Per-sample forward-denoised read counts for the read-tracking table.
    denoisedF <- setNames(numeric(length(sample.names)), sample.names)
    for(sam in sample.names) {
      cat("Processing:", sam, "\n")
      derepF <- derepFastq(filtFs[[sam]])
      ddF <- dada(derepF, err=errF, multithread=multithread)
      derepR <- derepFastq(filtRs[[sam]])
      ddR <- dada(derepR, err=errR, multithread=multithread)
      merger <- mergePairs(ddF, derepF, ddR, derepR,
                           minOverlap=min_overlap, maxMismatch=max_mismatch)
      mergers[[sam]] <- merger
      denoisedF[[sam]] <- getN(ddF)
    }
    rm(derepF); rm(derepR)
  }
  # Construct sequence table
  seqtab <- makeSequenceTable(mergers)
}
saveRDS(seqtab, file.path(marker_dir, "seqtab.rds"))

# Reload the merged sequence table just written above. (Any per-library merge
# already happened at the makeSequenceTable/mergeSequenceTables step.)
st1 <- readRDS(file.path(marker_dir, "seqtab.rds"))
# Remove chimeras
if (chimera_method != "none") {
  seqtab <- removeBimeraDenovo(st1, method=chimera_method, multithread=multithread)
} else {
  seqtab <- st1
}
write.csv(seqtab, file.path(marker_dir, "seqtab_clean.csv"), row.names = TRUE)
saveRDS(seqtab, file.path(marker_dir, "seqtab_clean.rds")) 
#saveRDS(t(seqtab), file.path(marker_dir, "seqtab_clean_t.rds"))

write.csv(t(seqtab), file.path(marker_dir, "seqtab_clean_t.csv"), row.names = TRUE)

# -------------------------------------------------------------------- #
# Read-tracking table: per-sample read counts at each step. Additive only;
# reads existing objects (out / dadaFs / mergers / seqtab) and writes a new
# file. Does NOT modify seqtab or any existing output.
if (pool && !use_per_library) {
  dadaFs_list <- if (is.list(dadaFs)) dadaFs else setNames(list(dadaFs), sample.names)
  denoisedF <- sapply(dadaFs_list, getN)
}
track_in <- as.data.frame(out)                       # cols: reads.in, reads.out
rownames(track_in) <- sub("\\.[Rr][12]\\.fastq.*$", "", rownames(track_in))
mergers_list <- if (is.data.frame(mergers)) setNames(list(mergers), sample.names) else mergers
mergedN <- sapply(mergers_list, getN)
nonchim <- rowSums(seqtab)
samp <- rownames(track_in)
track <- data.frame(
  sample   = samp,
  input    = as.integer(track_in[[1]]),
  filtered = as.integer(track_in[[2]]),
  denoised = as.integer(denoisedF[samp]),
  merged   = as.integer(mergedN[samp]),
  nonchim  = as.integer(nonchim[samp]),
  row.names = NULL,
  stringsAsFactors = FALSE
)
# Samples dropped after filtering have no downstream count: a genuine 0
# (real data loss surfaced in the report), not an error.
for (col in c("denoised", "merged", "nonchim")) track[[col]][is.na(track[[col]])] <- 0L
write.csv(track, file.path(marker_dir, "track_reads.csv"), row.names = FALSE)
cat("[INFO] Wrote read-tracking table:", file.path(marker_dir, "track_reads.csv"), "\n")

# Run-level ASV counts at the sequence-table stages, for the step-summary report.
# ASVs first exist as a table at the merge step: st1 is the merged table (pre-chimera,
# ncol = merged ASVs) and seqtab is the final non-chimeric table (ncol = nonchim ASVs).
feature_counts <- data.frame(
  step       = c("merged", "nonchim"),
  n_features = c(ncol(st1), ncol(seqtab)),
  stringsAsFactors = FALSE
)
write.csv(feature_counts, file.path(marker_dir, "feature_counts.csv"), row.names = FALSE)
cat("[INFO] Wrote feature counts:", file.path(marker_dir, "feature_counts.csv"), "\n")

# Per-sample ASV counts at the same stages (ASVs with at least one read in the sample),
# for the report's per-sample table. A sample absent from a table (all reads lost
# before it) has 0 ASVs there.
asvs_in <- function(tab) {
  n <- setNames(integer(length(samp)), samp)
  if (ncol(tab) > 0) {
    have <- intersect(samp, rownames(tab))
    n[have] <- as.integer(rowSums(tab[have, , drop = FALSE] > 0))
  }
  n
}
feature_counts_ps <- data.frame(
  sample  = samp,
  merged  = asvs_in(st1),
  nonchim = asvs_in(seqtab),
  row.names = NULL,
  stringsAsFactors = FALSE
)
write.csv(feature_counts_ps, file.path(marker_dir, "feature_counts_per_sample.csv"),
          row.names = FALSE)
cat("[INFO] Wrote per-sample feature counts:",
    file.path(marker_dir, "feature_counts_per_sample.csv"), "\n")

# Output a fasta for ecotag and blast
df_seq <- data.frame(sequence = colnames(seqtab))
df_seq <- df_seq %>%
  mutate(ASV_n = paste0("ASV", row_number())) %>%
  select(ASV_n, sequence)
write.csv(df_seq, file.path(marker_dir, "corresp_seq.csv"), row.names = FALSE)

# fasta convertion
df_to_fasta(file = df_seq, 
  output_file_path = file.path(marker_dir, "query.fasta"))

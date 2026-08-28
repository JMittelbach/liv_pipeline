#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) stop("FEHLER: Dieses Skript mit Rscript ausführen.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
source(file.path(dirname(script_path), "lib", "common.R"))

context <- step_context()
config <- context$config

require_command(c(
    "curl", "fastp", "fastqc", "featureCounts", "gzip", "hisat2",
    "hisat2-build", "hisat2-inspect", "hisat2_extract_splice_sites.py",
    "multiqc", "Rscript", "samtools"
))
require_r_packages(c("DESeq2", "SummarizedExperiment", "ggplot2", "ggrepel"))
require_nonempty_file(config$samples_tsv)
if (!dir.exists(config$raw_dir)) stopf("FEHLER: Rohdaten-Verzeichnis nicht gefunden: %s", config$raw_dir)
if (!length(list.files(config$raw_dir, pattern = "\\.fastq\\.gz$"))) {
    stop("FEHLER: In data/raw wurden keine .fastq.gz-Dateien gefunden. Dateien dort ablegen und erneut starten.", call. = FALSE)
}

is_positive_integer <- function(value) {
    length(value) == 1L && is.numeric(value) && is.finite(value) &&
        value > 0 && value == as.integer(value)
}

integer_settings <- c(
    config$threads,
    config$ram_budget_gb,
    config$hisat2_build_threads,
    config$fastp_quality,
    config$fastp_min_length,
    config$expected_replicates,
    config$min_count,
    config$min_samples,
    config$volcano_top_labels
)
if (any(!vapply(integer_settings, is_positive_integer, logical(1)))) {
    stop("FEHLER: Ganzzahlige Parameter müssen positiv sein.", call. = FALSE)
}
if (length(config$samtools_sort_memory) != 1L ||
        !grepl("^[1-9][0-9]*[KMG]$", config$samtools_sort_memory)) {
    stop("FEHLER: samtools_sort_memory muss z. B. als '1G' angegeben werden.", call. = FALSE)
}
memory_unit <- substr(config$samtools_sort_memory, nchar(config$samtools_sort_memory), nchar(config$samtools_sort_memory))
memory_value <- as.numeric(substr(config$samtools_sort_memory, 1L, nchar(config$samtools_sort_memory) - 1L))
memory_gb <- memory_value * switch(memory_unit, K = 1 / 1024^2, M = 1 / 1024, G = 1)
if (config$threads * memory_gb > config$ram_budget_gb * 0.75) {
    stop("FEHLER: samtools-Sortierpuffer überschreitet 75 % des RAM-Budgets; Parameter reduzieren.", call. = FALSE)
}
logical_settings <- c(
    config$hisat2_memory_map,
    config$verbose_commands,
    config$verbose_samples,
    config$run_interaction_lrt
)
if (length(logical_settings) != 4L || !is.logical(logical_settings) || anyNA(logical_settings)) {
    stop("FEHLER: HISAT2-, Log- und LRT-Schalter müssen TRUE/FALSE sein.", call. = FALSE)
}
if (length(config$strandedness) != 1L || !config$strandedness %in% 0:2) {
    stop("FEHLER: strandedness muss 0, 1 oder 2 sein.", call. = FALSE)
}
if (length(config$alpha) != 1L || !is.numeric(config$alpha) ||
        !is.finite(config$alpha) || config$alpha <= 0 || config$alpha > 1) {
    stop("FEHLER: alpha muss größer als 0 und höchstens 1 sein.", call. = FALSE)
}
if (length(config$deg_abs_log2fc) != 1L || !is.numeric(config$deg_abs_log2fc) ||
        !is.finite(config$deg_abs_log2fc) || config$deg_abs_log2fc < 0) {
    stop("FEHLER: deg_abs_log2fc muss eine endliche, nicht-negative Zahl sein.", call. = FALSE)
}
size_factor_types <- c(config$human_size_factor_type, config$virus_size_factor_type)
if (any(!size_factor_types %in% c("ratio", "poscounts", "iterate"))) {
    stop("FEHLER: Nicht unterstützter DESeq2-Normalisierungstyp.", call. = FALSE)
}

expected_columns <- c(
    "sample_id", "condition", "timepoint", "replicate", "fastq_r1", "fastq_r2"
)
samples <- read_samples(config)
if (!identical(names(samples), expected_columns)) {
    stop("FEHLER: samples.tsv hat nicht die erwarteten Spalten.", call. = FALSE)
}
if (anyNA(samples) || any(!nzchar(as.matrix(samples)))) {
    stop("FEHLER: samples.tsv enthält leere Werte.", call. = FALSE)
}
if (anyDuplicated(samples$sample_id) ||
        any(!grepl("^[A-Za-z0-9._-]+$", samples$sample_id))) {
    stop("FEHLER: sample_id muss eindeutig und dateinamen-sicher sein.", call. = FALSE)
}

expected_total <- length(config$condition_levels) *
    length(config$timepoint_levels) * config$expected_replicates
if (nrow(samples) != expected_total) {
    stopf("FEHLER: Erwartet wurden %s Samples, gefunden wurden %s.", expected_total, nrow(samples))
}
if (any(!samples$condition %in% config$condition_levels) ||
        any(!samples$timepoint %in% config$timepoint_levels)) {
    stop("FEHLER: Unbekannte Bedingung oder unbekannter Zeitpunkt in samples.tsv.", call. = FALSE)
}

replicate_number <- suppressWarnings(as.integer(samples$replicate))
if (anyNA(replicate_number) ||
        any(as.character(replicate_number) != samples$replicate) ||
        any(replicate_number < 1L) ||
        any(replicate_number > config$expected_replicates)) {
    stop("FEHLER: Replikate müssen von 1 bis expected_replicates nummeriert sein.", call. = FALSE)
}

design_key <- paste(samples$condition, samples$timepoint, sep = "__")
expected_keys <- as.vector(outer(
    config$condition_levels,
    config$timepoint_levels,
    paste,
    sep = "__"
))
if (any(table(factor(design_key, levels = expected_keys)) !=
        config$expected_replicates)) {
    stop("FEHLER: Das Bedingung-Zeitpunkt-Design ist nicht ausgeglichen.", call. = FALSE)
}
if (anyDuplicated(paste(design_key, samples$replicate, sep = "__"))) {
    stop("FEHLER: Replikatbezeichnungen sind innerhalb einer Designgruppe doppelt.", call. = FALSE)
}
if (!is.character(config$deseq_covariates) || anyNA(config$deseq_covariates) ||
        anyDuplicated(config$deseq_covariates)) {
    stop("FEHLER: deseq_covariates muss ein eindeutiger Zeichenvektor sein.", call. = FALSE)
}
allowed_covariates <- setdiff(
    expected_columns,
    c("sample_id", "condition", "timepoint", "fastq_r1", "fastq_r2")
)
if (any(!config$deseq_covariates %in% allowed_covariates)) {
    stopf(
        "FEHLER: Unbekannte DESeq2-Kovariate. Derzeit verfügbar: %s",
        paste(allowed_covariates, collapse = ", ")
    )
}
if (isTRUE(config$run_interaction_lrt) && length(config$timepoint_levels) < 2L) {
    stop("FEHLER: Der Interaktions-LRT benötigt mindestens zwei Zeitpunkte.", call. = FALSE)
}

validate_contrasts <- function(contrasts, conditions, label) {
    if (!is.list(contrasts) || !length(contrasts)) {
        stopf("FEHLER: %s_contrasts muss mindestens einen Kontrast enthalten.", label)
    }
    result_names <- character()
    for (index in seq_along(contrasts)) {
        contrast <- contrasts[[index]]
        required <- c("numerator", "denominator", "timepoints")
        if (!is.list(contrast) || !all(required %in% names(contrast))) {
            stopf(
                "FEHLER: %s-Kontrast %s benötigt numerator, denominator und timepoints.",
                label, index
            )
        }
        numerator <- contrast$numerator
        denominator <- contrast$denominator
        timepoints <- contrast$timepoints
        if (length(numerator) != 1L || length(denominator) != 1L ||
                !is.character(numerator) || !is.character(denominator) ||
                is.na(numerator) || is.na(denominator) ||
                numerator == denominator ||
                !all(c(numerator, denominator) %in% conditions)) {
            stopf("FEHLER: Ungültige Bedingungen in %s-Kontrast %s.", label, index)
        }
        if (!is.character(timepoints) || !length(timepoints) ||
                anyNA(timepoints) || anyDuplicated(timepoints) ||
                any(!timepoints %in% config$timepoint_levels)) {
            stopf("FEHLER: Ungültige timepoints in %s-Kontrast %s.", label, index)
        }
        result_names <- c(
            result_names,
            paste0(numerator, "_vs_", denominator, "_at_", timepoints)
        )
    }
    if (anyDuplicated(result_names)) {
        stopf("FEHLER: %s_contrasts erzeugt doppelte Ergebnisnamen.", label)
    }
    invisible(result_names)
}

if (!all(config$virus_analysis_conditions %in% config$condition_levels) ||
        "mock_infected" %in% config$virus_analysis_conditions) {
    stop("FEHLER: virus_analysis_conditions darf nur infizierte Bedingungen enthalten.", call. = FALSE)
}
validate_contrasts(config$virus_contrasts, config$virus_analysis_conditions, "virus")
if (!identical(config$human_analysis_conditions, config$condition_levels)) {
    stop("FEHLER: human_analysis_conditions muss alle condition_levels in derselben Reihenfolge enthalten.", call. = FALSE)
}
validate_contrasts(config$human_contrasts, config$human_analysis_conditions, "human")

fastqs <- sample_fastq_paths(samples, context$project_dir)
all_fastqs <- c(fastqs$r1, fastqs$r2)
if (any(fastqs$r1 == fastqs$r2) || anyDuplicated(all_fastqs)) {
    stop("FEHLER: FASTQ-Pfade müssen eindeutig sein; R1 und R2 müssen verschieden sein.", call. = FALSE)
}
if (any(!grepl("\\.fastq\\.gz$", all_fastqs))) {
    stop("FEHLER: Alle Eingaben müssen auf .fastq.gz enden.", call. = FALSE)
}
if (any(sub("_R1_001\\.fastq\\.gz$", "", fastqs$r1) !=
        sub("_R2_001\\.fastq\\.gz$", "", fastqs$r2))) {
    stop("FEHLER: Mindestens ein R1/R2-Dateipaar passt vom Namen nicht zusammen.", call. = FALSE)
}

invisible(vapply(all_fastqs, require_nonempty_file, character(1)))
canonical_fastqs <- normalizePath(all_fastqs, mustWork = TRUE)
if (anyDuplicated(canonical_fastqs)) {
    stop("FEHLER: Jede physische FASTQ-Datei darf nur einmal zugewiesen werden.", call. = FALSE)
}
for (fastq in all_fastqs) run_command("gzip", c("-t", fastq))

# Reject unlisted FASTQs so an accidentally omitted sample is visible.
observed_fastqs <- list.files(
    config$raw_dir,
    pattern = "\\.fastq\\.gz$",
    full.names = TRUE
)
if (!setequal(
        normalizePath(observed_fastqs, mustWork = TRUE),
        normalizePath(all_fastqs, mustWork = TRUE)
    )) {
    stop("FEHLER: data/raw enthält FASTQs, die nicht exakt in samples.tsv stehen.", call. = FALSE)
}

log_message("Eingabeprüfung erfolgreich für ", nrow(samples), " Paired-End-Samples.")

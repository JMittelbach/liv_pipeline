#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) stop("FEHLER: Dieses Skript mit Rscript ausführen.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
source(file.path(dirname(script_path), "lib", "common.R"))

context <- step_context()
config <- context$config

key_results <- data.frame(
    category = c(
        "Counts", "Counts", "QC", "QC", "QC", "QC",
        "Differential expression", "Differential expression", "QC"
    ),
    description = c(
        "Human raw gene-count matrix for all samples",
        "Viral raw gene-count matrix for all samples",
        "Read composition per sample",
        "Read composition aggregated by condition and timepoint",
        "Read composition plot (percent)",
        "Read composition plot (pair counts)",
        "Human DEG summary",
        "Viral DEG summary",
        "Complete MultiQC report"
    ),
    path = c(
        file.path(config$counts_dir, "human_raw_counts_all_samples.tsv"),
        file.path(config$counts_dir, "virus_raw_counts_all_samples.tsv"),
        file.path(config$results_dir, "qc", "read_composition", "read_composition_by_sample.csv"),
        file.path(config$results_dir, "qc", "read_composition", "read_composition_by_group.csv"),
        file.path(config$results_dir, "qc", "read_composition", "read_composition_percent.pdf"),
        file.path(config$results_dir, "qc", "read_composition", "read_composition_counts.pdf"),
        file.path(config$deseq2_dir, "human", "tables", "DEG_summary.tsv"),
        file.path(config$deseq2_dir, "virus", "tables", "DEG_summary.tsv"),
        file.path(config$results_dir, "qc", "multiqc", "complete_pipeline_multiqc.html")
    ),
    format = c("TSV", "TSV", "CSV", "CSV", "PDF", "PDF", "TSV", "TSV", "HTML"),
    stringsAsFactors = FALSE
)

missing_key_results <- key_results$path[!file.exists(key_results$path)]
if (length(missing_key_results)) {
    stopf(
        "FEHLER: Erwartete Ergebnisdateien fehlen:\n%s",
        paste(paste0("- ", missing_key_results), collapse = "\n")
    )
}

# Add all comparison-specific DEG tables and volcano plots to the manifest.
detail_files <- c(
    list.files(
        config$deseq2_dir,
        pattern = "[.]DEG[.](tsv)$",
        recursive = TRUE,
        full.names = TRUE
    ),
    list.files(
        config$deseq2_dir,
        pattern = "^volcano_.+[.](pdf|png)$",
        recursive = TRUE,
        full.names = TRUE
    )
)
if (length(detail_files)) {
    detail_manifest <- data.frame(
        category = ifelse(grepl("volcano_", basename(detail_files)), "Volcano plot", "DEG table"),
        description = ifelse(
            grepl("volcano_", basename(detail_files)),
            "Comparison-specific volcano plot",
            "Comparison-specific significant DEG list"
        ),
        path = detail_files,
        format = toupper(tools::file_ext(detail_files)),
        stringsAsFactors = FALSE
    )
    key_results <- rbind(key_results, detail_manifest)
}

project_prefix <- paste0(normalizePath(context$project_dir, mustWork = TRUE), .Platform$file.sep)
absolute_paths <- normalizePath(key_results$path, mustWork = TRUE)
if (any(!startsWith(absolute_paths, project_prefix))) {
    stop("FEHLER: Ergebnisdatei liegt unerwartet außerhalb des Projektordners.", call. = FALSE)
}
key_results$path <- substring(absolute_paths, nchar(project_prefix) + 1L)
key_results <- key_results[order(key_results$category, key_results$path), ]

manifest_tsv <- file.path(config$results_dir, "result_manifest.tsv")
manifest_csv <- file.path(config$results_dir, "result_manifest.csv")
write.table(key_results, manifest_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
write.csv(key_results, manifest_csv, row.names = FALSE)

guide <- c(
    "LIV PIPELINE RESULTS",
    "====================",
    "",
    "Start here:",
    "1. Open qc/multiqc/complete_pipeline_multiqc.html for overall quality control.",
    "2. Open qc/read_composition/read_composition_percent.pdf for human/virus/other read fractions.",
    "3. Use counts/*_raw_counts_all_samples.tsv for the two complete raw count matrices.",
    "4. Use deseq2/*/tables/DEG_summary.tsv and the comparison-specific DEG tables.",
    "5. Open deseq2/*/plots/volcano_*.pdf for vector-quality volcano plots.",
    "",
    "result_manifest.tsv and result_manifest.csv provide a searchable list of key outputs.",
    "TSV/CSV files are plain tables that can be opened in R, Excel, or LibreOffice."
)
writeLines(guide, file.path(config$results_dir, "RESULTS_GUIDE.txt"))
log_message("Ergebnisübersicht erstellt: ", manifest_tsv)

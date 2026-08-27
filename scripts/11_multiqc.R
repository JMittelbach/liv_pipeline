#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) stop("FEHLER: Dieses Skript mit Rscript ausführen.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
source(file.path(dirname(script_path), "lib", "common.R"))

context <- step_context()
config <- context$config
require_command("multiqc")
require_nonempty_file(file.path(config$counts_dir, "human_gene_counts.txt.summary"))
require_nonempty_file(file.path(config$counts_dir, "virus_gene_counts.txt.summary"))

output_dir <- file.path(config$results_dir, "qc", "multiqc")
ensure_dir(output_dir)
run_command(
    "multiqc",
    c(
        "--force",
        "--outdir", output_dir,
        "--filename", "complete_pipeline_multiqc.html",
        file.path(config$results_dir, "qc", "raw_fastqc"),
        file.path(config$results_dir, "qc", "fastp"),
        config$human_filter_dir,
        file.path(config$results_dir, "qc", "nonhuman_fastqc"),
        config$human_alignment_dir,
        file.path(config$results_dir, "qc", "human_alignment"),
        config$alignment_dir,
        file.path(config$results_dir, "qc", "virus_alignment"),
        config$counts_dir
    )
)
log_message("Zusammengefasster MultiQC-Bericht abgeschlossen: ", output_dir)

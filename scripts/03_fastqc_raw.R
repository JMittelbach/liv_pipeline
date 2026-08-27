#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) stop("FEHLER: Dieses Skript mit Rscript ausführen.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
source(file.path(dirname(script_path), "lib", "common.R"))

context <- step_context()
config <- context$config
require_command("fastqc")
samples <- read_samples(config)
fastqs <- sample_fastq_paths(samples, context$project_dir)
all_fastqs <- as.vector(rbind(fastqs$r1, fastqs$r2))
invisible(vapply(all_fastqs, require_nonempty_file, character(1)))

output_dir <- file.path(config$results_dir, "qc", "raw_fastqc")
ensure_dir(output_dir)
run_command(
    "fastqc",
    c("--threads", config$threads, "--outdir", output_dir, all_fastqs)
)
log_message("Raw-FastQC abgeschlossen: ", output_dir)

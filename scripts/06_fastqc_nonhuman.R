#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) stop("FEHLER: Dieses Skript mit Rscript ausführen.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
source(file.path(dirname(script_path), "lib", "common.R"))

context <- step_context()
config <- context$config
require_command("fastqc")
samples <- read_samples(config)
filtered_fastqs <- as.vector(rbind(
    file.path(config$nonhuman_dir, paste0(samples$sample_id, "_R1.nonhuman.fastq.gz")),
    file.path(config$nonhuman_dir, paste0(samples$sample_id, "_R2.nonhuman.fastq.gz"))
))
invisible(vapply(filtered_fastqs, require_nonempty_file, character(1)))

has_fastq_records <- function(path) {
    connection <- gzfile(path, open = "rt")
    on.exit(close(connection), add = TRUE)
    length(readLines(connection, n = 1L, warn = FALSE)) > 0L
}
has_records <- vapply(filtered_fastqs, has_fastq_records, logical(1))
if (any(has_records[seq(1L, length(has_records), by = 2L)] !=
        has_records[seq(2L, length(has_records), by = 2L)])) {
    stop("FEHLER: Ein gefiltertes Read-Paar enthält nur in einem Mate Reads.", call. = FALSE)
}
if (!any(has_records)) {
    log_message("Alle Human-gefilterten FASTQs sind leer; FastQC wird übersprungen.")
    quit(save = "no", status = 0L)
}
filtered_fastqs <- filtered_fastqs[has_records]

output_dir <- file.path(config$results_dir, "qc", "nonhuman_fastqc")
ensure_dir(output_dir)
run_command(
    "fastqc",
    c("--threads", config$threads, "--outdir", output_dir, filtered_fastqs)
)
log_message("FastQC nach Human-Filterung abgeschlossen: ", output_dir)

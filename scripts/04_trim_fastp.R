#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) stop("FEHLER: Dieses Skript mit Rscript ausführen.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
source(file.path(dirname(script_path), "lib", "common.R"))

context <- step_context()
config <- context$config
require_command("fastp")
samples <- read_samples(config)
fastqs <- sample_fastq_paths(samples, context$project_dir)
report_dir <- file.path(config$results_dir, "qc", "fastp")
ensure_dir(config$trimmed_dir)
ensure_dir(report_dir)

for (row in seq_len(nrow(samples))) {
    sample_id <- samples$sample_id[[row]]
    output_r1 <- file.path(config$trimmed_dir, paste0(sample_id, "_R1.trimmed.fastq.gz"))
    output_r2 <- file.path(config$trimmed_dir, paste0(sample_id, "_R2.trimmed.fastq.gz"))

    if (isTRUE(config$verbose_samples)) {
        log_message("Trimme ", sample_id, ".")
    }
    run_command(
        "fastp",
        c(
            "--in1", fastqs$r1[[row]],
            "--in2", fastqs$r2[[row]],
            "--out1", output_r1,
            "--out2", output_r2,
            "--detect_adapter_for_pe",
            "--qualified_quality_phred", config$fastp_quality,
            "--length_required", config$fastp_min_length,
            "--thread", config$threads,
            "--html", file.path(report_dir, paste0(sample_id, ".fastp.html")),
            "--json", file.path(report_dir, paste0(sample_id, ".fastp.json")),
            "--report_title", sample_id
        )
    )
    require_nonempty_file(output_r1)
    require_nonempty_file(output_r2)
}

log_message("Trimming abgeschlossen: ", config$trimmed_dir)

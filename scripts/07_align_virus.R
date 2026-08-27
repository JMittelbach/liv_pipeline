#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) stop("FEHLER: Dieses Skript mit Rscript ausführen.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
source(file.path(dirname(script_path), "lib", "common.R"))

context <- step_context()
config <- context$config
require_command(c("hisat2", "hisat2-inspect", "samtools"))
if (!command_succeeds("hisat2-inspect", c("-s", config$virus_index_prefix))) {
    stop("FEHLER: Virus-HISAT2-Index fehlt. Zuerst 01 und 02 ausführen.", call. = FALSE)
}
ensure_dir(config$alignment_dir)

strand_args <- switch(
    as.character(config$strandedness),
    "0" = character(),
    "1" = c("--rna-strandness", "FR"),
    "2" = c("--rna-strandness", "RF"),
    stop("FEHLER: strandedness muss 0, 1 oder 2 sein.", call. = FALSE)
)

samples <- read_samples(config)
for (sample_id in samples$sample_id) {
    input_r1 <- file.path(config$nonhuman_dir, paste0(sample_id, "_R1.nonhuman.fastq.gz"))
    input_r2 <- file.path(config$nonhuman_dir, paste0(sample_id, "_R2.nonhuman.fastq.gz"))
    bam_file <- file.path(config$alignment_dir, paste0(sample_id, ".sorted.bam"))
    summary_file <- file.path(
        config$alignment_dir,
        paste0(sample_id, ".virus_hisat2_summary.txt")
    )
    require_nonempty_file(input_r1)
    require_nonempty_file(input_r2)

    temporary_sam <- tempfile(
        pattern = paste0(sample_id, "_virus_"),
        tmpdir = config$alignment_dir,
        fileext = ".sam"
    )
    if (isTRUE(config$verbose_samples)) {
        log_message("Mappe ", sample_id, " auf ", config$virus_accession, ".")
    }

    tryCatch(
        {
            run_command(
                "hisat2",
                c(
                    "--very-sensitive",
                    "-p", config$threads,
                    if (isTRUE(config$hisat2_memory_map)) "--mm" else character(),
                    "-x", config$virus_index_prefix,
                    "-1", input_r1,
                    "-2", input_r2,
                    "--new-summary",
                    "--summary-file", summary_file,
                    "--rg-id", sample_id,
                    "--rg", paste0("SM:", sample_id),
                    strand_args,
                    "-S", temporary_sam
                )
            )
            require_nonempty_file(temporary_sam)
            require_nonempty_file(summary_file)
            run_command(
                "samtools",
                c(
                    "sort", "-@", config$threads,
                    "-m", config$samtools_sort_memory,
                    "-o", bam_file,
                    temporary_sam
                )
            )
            require_nonempty_file(bam_file)
            run_command("samtools", c("index", "-@", config$threads, bam_file))
        },
        finally = {
            if (file.exists(temporary_sam)) file.remove(temporary_sam)
        }
    )
}

log_message("Virus-Mapping abgeschlossen: ", config$alignment_dir)

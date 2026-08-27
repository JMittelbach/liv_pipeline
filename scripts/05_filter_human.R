#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) stop("FEHLER: Dieses Skript mit Rscript ausführen.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
source(file.path(dirname(script_path), "lib", "common.R"))

context <- step_context()
config <- context$config
require_command(c("hisat2", "hisat2-inspect", "samtools"))
if (!command_succeeds("hisat2-inspect", c("-s", config$human_index_prefix))) {
    stop("FEHLER: Human-HISAT2-Index fehlt. Zuerst 01 und 02 ausführen.", call. = FALSE)
}
require_nonempty_file(config$human_splice_sites)
ensure_dir(config$human_filter_dir)
ensure_dir(config$human_alignment_dir)
ensure_dir(config$nonhuman_dir)

samples <- read_samples(config)
null_device <- if (.Platform$OS.type == "windows") "NUL" else "/dev/null"

for (sample_id in samples$sample_id) {
    input_r1 <- file.path(config$trimmed_dir, paste0(sample_id, "_R1.trimmed.fastq.gz"))
    input_r2 <- file.path(config$trimmed_dir, paste0(sample_id, "_R2.trimmed.fastq.gz"))
    output_r1 <- file.path(config$nonhuman_dir, paste0(sample_id, "_R1.nonhuman.fastq.gz"))
    output_r2 <- file.path(config$nonhuman_dir, paste0(sample_id, "_R2.nonhuman.fastq.gz"))
    human_bam <- file.path(
        config$human_alignment_dir,
        paste0(sample_id, ".sorted.bam")
    )
    summary_file <- file.path(
        config$human_filter_dir,
        paste0(sample_id, ".human_hisat2_summary.txt")
    )
    require_nonempty_file(input_r1)
    require_nonempty_file(input_r2)

    # Keep only pairs for which both mates are unmapped to GRCh38.
    temporary_sam <- tempfile(
        pattern = paste0(sample_id, "_human_"),
        tmpdir = config$human_filter_dir,
        fileext = ".sam"
    )
    temporary_bam <- paste0(temporary_sam, ".namesorted.bam")
    if (isTRUE(config$verbose_samples)) {
        log_message("Entferne Human-Reads aus ", sample_id, ".")
    }

    tryCatch(
        {
            run_command(
                "hisat2",
                c(
                    "--very-sensitive",
                    "-p", config$threads,
                    if (isTRUE(config$hisat2_memory_map)) "--mm" else character(),
                    "-x", config$human_index_prefix,
                    "-1", input_r1,
                    "-2", input_r2,
                    "--known-splicesite-infile", config$human_splice_sites,
                    "--new-summary",
                    "--summary-file", summary_file,
                    "--rg-id", sample_id,
                    "--rg", paste0("SM:", sample_id),
                    "-S", temporary_sam
                )
            )
            require_nonempty_file(temporary_sam)
            require_nonempty_file(summary_file)
            run_command(
                "samtools",
                c(
                    "sort", "-n", "-@", config$threads,
                    "-m", config$samtools_sort_memory,
                    "-o", temporary_bam,
                    temporary_sam
                )
            )
            run_command(
                "samtools",
                c(
                    "fastq",
                    "-@", config$threads,
                    "-f", "12",
                    "-F", "2304",
                    "-1", output_r1,
                    "-2", output_r2,
                    "-0", null_device,
                    "-s", null_device,
                    "-n",
                    temporary_bam
                )
            )
            require_nonempty_file(output_r1)
            require_nonempty_file(output_r2)
            run_command("gzip", c("-t", output_r1))
            run_command("gzip", c("-t", output_r2))
            # Keep a coordinate-sorted host BAM so human expression can be counted.
            run_command(
                "samtools",
                c(
                    "sort", "-@", config$threads,
                    "-m", config$samtools_sort_memory,
                    "-o", human_bam, temporary_bam
                )
            )
            require_nonempty_file(human_bam)
            run_command("samtools", c("index", "-@", config$threads, human_bam))
        },
        finally = {
            for (temporary_file in c(temporary_sam, temporary_bam)) {
                if (file.exists(temporary_file)) file.remove(temporary_file)
            }
        }
    )
}

log_message("Human-Filterung abgeschlossen: ", config$nonhuman_dir)

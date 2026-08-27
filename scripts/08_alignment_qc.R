#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) stop("FEHLER: Dieses Skript mit Rscript ausführen.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
source(file.path(dirname(script_path), "lib", "common.R"))

context <- step_context()
config <- context$config
require_command("samtools")
samples <- read_samples(config)

write_alignment_qc <- function(bam_dir, qc_dir, label) {
    ensure_dir(qc_dir)
    for (sample_id in samples$sample_id) {
        bam_file <- file.path(bam_dir, paste0(sample_id, ".sorted.bam"))
        flagstat_file <- file.path(qc_dir, paste0(sample_id, ".flagstat.txt"))
        idxstats_file <- file.path(qc_dir, paste0(sample_id, ".idxstats.tsv"))
        require_nonempty_file(bam_file)
        run_command("samtools", c("quickcheck", "-v", bam_file))
        run_command(
            "samtools",
            c("flagstat", "-@", config$threads, bam_file),
            stdout = flagstat_file
        )
        run_command("samtools", c("idxstats", bam_file), stdout = idxstats_file)
        require_nonempty_file(flagstat_file)
        require_nonempty_file(idxstats_file)
    }
    log_message(label, "-Alignment-QC abgeschlossen: ", qc_dir)
}

write_alignment_qc(
    config$human_alignment_dir,
    file.path(config$results_dir, "qc", "human_alignment"),
    "Human"
)
write_alignment_qc(config$alignment_dir, file.path(config$results_dir, "qc", "virus_alignment"), "Virus")

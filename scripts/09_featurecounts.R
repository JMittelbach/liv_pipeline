#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) stop("FEHLER: Dieses Skript mit Rscript ausführen.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
source(file.path(dirname(script_path), "lib", "common.R"))

context <- step_context()
config <- context$config
require_command(c("featureCounts", "samtools"))
require_nonempty_file(config$virus_saf)
require_nonempty_file(config$human_gtf)
ensure_dir(config$counts_dir)

samples <- read_samples(config)
virus_bam_files <- file.path(
    config$alignment_dir,
    paste0(samples$sample_id, ".sorted.bam")
)
human_bam_files <- file.path(
    config$human_alignment_dir,
    paste0(samples$sample_id, ".sorted.bam")
)
for (bam_file in c(human_bam_files, virus_bam_files)) {
    require_nonempty_file(bam_file)
    run_command("samtools", c("quickcheck", "-v", bam_file))
}

# Count host genes from the retained Human BAM files.
human_counts_file <- file.path(config$counts_dir, "human_gene_counts.txt")
run_command(
    "featureCounts",
    c(
        "-T", config$threads,
        "-F", "GTF",
        "-a", config$human_gtf,
        "-o", human_counts_file,
        "-t", "exon",
        "-g", "gene_id",
        "-s", config$strandedness,
        "-p",
        "--countReadPairs",
        "-B",
        "-C",
        human_bam_files
    )
)
require_nonempty_file(human_counts_file)
require_nonempty_file(paste0(human_counts_file, ".summary"))

# Count viral genes from the reads that survived human depletion.
virus_counts_file <- file.path(config$counts_dir, "virus_gene_counts.txt")
run_command(
    "featureCounts",
    c(
        "-T", config$threads,
        "-F", "SAF",
        "-a", config$virus_saf,
        "-o", virus_counts_file,
        "-s", config$strandedness,
        "-p",
        "--countReadPairs",
        "-B",
        "-C",
        virus_bam_files
    )
)
require_nonempty_file(virus_counts_file)
require_nonempty_file(paste0(virus_counts_file, ".summary"))
log_message("Human- und Virus-Count-Matrizen abgeschlossen: ", config$counts_dir)

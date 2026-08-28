#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) stop("FEHLER: Dieses Skript mit Rscript ausführen.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
source(file.path(dirname(script_path), "lib", "common.R"))

context <- step_context()
config <- context$config
require_command("samtools")
require_r_packages("ggplot2")
suppressPackageStartupMessages(library(ggplot2))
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

samtools_pair_count <- function(bam_file, include_flag) {
    count_file <- tempfile(pattern = "samtools_count_", fileext = ".txt")
    on.exit(if (file.exists(count_file)) file.remove(count_file), add = TRUE)
    # Count primary read-1 records so each paired-end fragment is counted once.
    run_command(
        "samtools",
        c(
            "view", "-@", config$threads, "-c",
            "-f", include_flag,
            "-F", "2304",
            bam_file
        ),
        stdout = count_file
    )
    value <- suppressWarnings(as.numeric(readLines(count_file, warn = FALSE)))
    if (length(value) != 1L || !is.finite(value) || value < 0 || value != round(value)) {
        stopf("FEHLER: Read-Paarzahl konnte nicht aus BAM gelesen werden: %s", bam_file)
    }
    as.integer(value)
}

# Build mutually exclusive categories from the sequential host/virus mapping:
# host-associated = removed before viral mapping; viral = proper viral pairs;
# other = pairs surviving host depletion but not mapping properly to the virus.
composition_rows <- lapply(seq_len(nrow(samples)), function(row) {
    sample_id <- samples$sample_id[[row]]
    human_bam <- file.path(config$human_alignment_dir, paste0(sample_id, ".sorted.bam"))
    virus_bam <- file.path(config$alignment_dir, paste0(sample_id, ".sorted.bam"))
    total_pairs <- samtools_pair_count(human_bam, "64")
    nonhuman_pairs <- samtools_pair_count(virus_bam, "64")
    viral_pairs <- samtools_pair_count(virus_bam, "67")
    host_pairs <- total_pairs - nonhuman_pairs
    other_pairs <- nonhuman_pairs - viral_pairs
    if (total_pairs <= 0L || any(c(host_pairs, viral_pairs, other_pairs) < 0L)) {
        stopf("FEHLER: Inkonsistente Read-Anteile für Sample %s.", sample_id)
    }
    data.frame(
        sample_id = sample_id,
        condition = samples$condition[[row]],
        timepoint = samples$timepoint[[row]],
        replicate = samples$replicate[[row]],
        total_trimmed_pairs = total_pairs,
        human_associated_pairs = host_pairs,
        viral_properly_mapped_pairs = viral_pairs,
        other_nonhuman_pairs = other_pairs,
        human_percent = 100 * host_pairs / total_pairs,
        virus_percent = 100 * viral_pairs / total_pairs,
        other_percent = 100 * other_pairs / total_pairs,
        stringsAsFactors = FALSE
    )
})
composition <- do.call(rbind, composition_rows)
composition_dir <- file.path(config$results_dir, "qc", "read_composition")
ensure_dir(composition_dir)
write.table(
    composition,
    file.path(composition_dir, "read_composition_by_sample.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)
write.csv(
    composition,
    file.path(composition_dir, "read_composition_by_sample.csv"),
    row.names = FALSE
)

overall <- aggregate(
    cbind(
        total_trimmed_pairs,
        human_associated_pairs,
        viral_properly_mapped_pairs,
        other_nonhuman_pairs
    ) ~ condition + timepoint,
    data = composition,
    FUN = sum
)
overall$human_percent <- 100 * overall$human_associated_pairs / overall$total_trimmed_pairs
overall$virus_percent <- 100 * overall$viral_properly_mapped_pairs / overall$total_trimmed_pairs
overall$other_percent <- 100 * overall$other_nonhuman_pairs / overall$total_trimmed_pairs
write.table(
    overall,
    file.path(composition_dir, "read_composition_by_group.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)
write.csv(
    overall,
    file.path(composition_dir, "read_composition_by_group.csv"),
    row.names = FALSE
)

make_long <- function(value_columns, value_name) {
    components <- c("Human-associated", "Virus mapped", "Other non-human")
    output <- do.call(rbind, lapply(seq_along(value_columns), function(index) {
        data.frame(
            sample_id = composition$sample_id,
            condition = composition$condition,
            timepoint = composition$timepoint,
            replicate = composition$replicate,
            component = components[[index]],
            value = composition[[value_columns[[index]]]],
            stringsAsFactors = FALSE
        )
    }))
    output$component <- factor(output$component, levels = components)
    names(output)[names(output) == "value"] <- value_name
    output
}

plot_theme <- theme_minimal(base_size = 11) +
    theme(
        legend.position = "top",
        panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold")
    )
fill_colours <- c(
    "Human-associated" = "#4C78A8",
    "Virus mapped" = "#E45756",
    "Other non-human" = "#B8B8B8"
)

percent_long <- make_long(
    c("human_percent", "virus_percent", "other_percent"),
    "percent"
)
percent_plot <- ggplot(
    percent_long,
    aes(x = factor(replicate), y = percent, fill = component)
) +
    geom_col(width = 0.78) +
    facet_grid(timepoint ~ condition) +
    scale_fill_manual(values = fill_colours) +
    scale_y_continuous(
        limits = c(0, 100),
        breaks = seq(0, 100, 20),
        labels = function(value) paste0(value, "%"),
        expand = c(0, 0)
    ) +
    labs(
        title = "Read-pair composition after sequential mapping",
        x = "Replicate",
        y = "Fraction of trimmed read pairs",
        fill = NULL
    ) +
    plot_theme
ggsave(
    file.path(composition_dir, "read_composition_percent.pdf"),
    percent_plot,
    width = 10.5, height = 6.5, units = "in", useDingbats = FALSE
)
ggsave(
    file.path(composition_dir, "read_composition_percent.png"),
    percent_plot,
    width = 10.5, height = 6.5, units = "in", dpi = 300
)

count_long <- make_long(
    c("human_associated_pairs", "viral_properly_mapped_pairs", "other_nonhuman_pairs"),
    "pairs"
)
count_plot <- ggplot(
    count_long,
    aes(x = factor(replicate), y = pairs, fill = component)
) +
    geom_col(width = 0.78) +
    facet_grid(timepoint ~ condition, scales = "free_y") +
    scale_fill_manual(values = fill_colours) +
    labs(
        title = "Read-pair counts after sequential mapping",
        x = "Replicate",
        y = "Read pairs",
        fill = NULL
    ) +
    plot_theme
ggsave(
    file.path(composition_dir, "read_composition_counts.pdf"),
    count_plot,
    width = 10.5, height = 6.5, units = "in", useDingbats = FALSE
)
ggsave(
    file.path(composition_dir, "read_composition_counts.png"),
    count_plot,
    width = 10.5, height = 6.5, units = "in", dpi = 300
)
log_message("Read-Kompositions-QC abgeschlossen: ", composition_dir)

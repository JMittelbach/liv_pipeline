#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) stop("FEHLER: Dieses Skript mit Rscript ausführen.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
source(file.path(dirname(script_path), "lib", "common.R"))

context <- step_context()
config <- context$config
ensure_dir(dirname(config$samples_tsv))

raw_fastqs <- list.files(
    config$raw_dir,
    pattern = "\\.fastq\\.gz$",
    full.names = TRUE
)
if (!length(raw_fastqs)) {
    stop("FEHLER: Keine .fastq.gz-Dateien in data/raw gefunden.", call. = FALSE)
}

# The public repository contains no sample filenames; infer metadata locally.
filename_pattern <- paste0(
    "^([0-9]+)_R([0-9]+)_([^_]+)_(.+)_S([0-9]+)_R([12])_001",
    "\\.fastq\\.gz$"
)
parse_one <- function(path) {
    filename <- basename(path)
    fields <- regmatches(filename, regexec(filename_pattern, filename, perl = TRUE))[[1L]]
    if (!length(fields)) {
        stopf(
            "FEHLER: FASTQ-Dateiname passt nicht zum erwarteten Muster: %s",
            filename
        )
    }
    data.frame(
        pool = fields[[2L]],
        replicate = as.integer(fields[[3L]]),
        timepoint = fields[[4L]],
        condition = fields[[5L]],
        library_number = fields[[6L]],
        mate = fields[[7L]],
        path = path,
        stringsAsFactors = FALSE
    )
}

parsed <- do.call(rbind, lapply(raw_fastqs, parse_one))
if (anyNA(parsed$replicate) || any(parsed$replicate < 1L)) {
    stop("FEHLER: Replikatnummern konnten nicht aus den FASTQ-Namen gelesen werden.", call. = FALSE)
}
if (any(!parsed$condition %in% config$condition_levels)) {
    stopf(
        "FEHLER: Unbekannte Bedingung in FASTQ-Namen. Erwartet: %s",
        paste(config$condition_levels, collapse = ", ")
    )
}
if (any(!parsed$timepoint %in% config$timepoint_levels)) {
    stopf(
        "FEHLER: Unbekannter Zeitpunkt in FASTQ-Namen. Erwartet: %s",
        paste(config$timepoint_levels, collapse = ", ")
    )
}

# Include pool and S-number so every physical R1/R2 pair is checked exactly once.
parsed$pair_key <- paste(
    parsed$pool,
    parsed$replicate,
    parsed$timepoint,
    parsed$condition,
    parsed$library_number,
    sep = "__"
)
pair_groups <- split(parsed, parsed$pair_key)
if (any(vapply(pair_groups, nrow, integer(1L)) != 2L) ||
        any(vapply(pair_groups, function(x) identical(sort(x$mate), c("1", "2")), logical(1L)) == FALSE)) {
    stop("FEHLER: Nicht jedes FASTQ-Paar enthält genau ein R1 und ein R2.", call. = FALSE)
}

parsed$library_key <- paste(parsed$condition, parsed$timepoint, parsed$replicate, sep = "__")
unique_library_pairs <- unique(parsed[c("library_key", "pair_key")])
if (anyDuplicated(unique_library_pairs$library_key)) {
    stop("FEHLER: Mehrere FASTQ-Paare verwenden dieselbe Bedingung/Zeitpunkt/Replikat-Kombination.", call. = FALSE)
}

library_keys <- unique(parsed$library_key)
records <- lapply(library_keys, function(key) {
    rows <- parsed[parsed$library_key == key, , drop = FALSE]
    pair_keys <- unique(rows$pair_key)
    if (length(pair_keys) != 1L) stop("FEHLER: Interner Paar-Schlüssel ist nicht eindeutig.", call. = FALSE)
    r1 <- rows$path[rows$mate == "1"]
    r2 <- rows$path[rows$mate == "2"]
    data.frame(
        sample_id = paste(rows$condition[[1L]], rows$timepoint[[1L]],
                          paste0("rep", rows$replicate[[1L]]), sep = "_"),
        condition = rows$condition[[1L]],
        timepoint = rows$timepoint[[1L]],
        replicate = as.character(rows$replicate[[1L]]),
        fastq_r1 = file.path("data", "raw", basename(r1[[1L]])),
        fastq_r2 = file.path("data", "raw", basename(r2[[1L]])),
        stringsAsFactors = FALSE
    )
})
samples <- do.call(rbind, records)
if (anyDuplicated(samples$sample_id)) {
    stop("FEHLER: Die automatisch erzeugten sample_id-Werte sind nicht eindeutig.", call. = FALSE)
}
samples <- samples[order(
    match(samples$condition, config$condition_levels),
    match(samples$timepoint, config$timepoint_levels),
    as.integer(samples$replicate)
), , drop = FALSE]
expected_total <- length(config$condition_levels) *
    length(config$timepoint_levels) * config$expected_replicates
if (nrow(samples) != expected_total ||
        any(with(samples, table(condition, timepoint)) != config$expected_replicates)) {
    stopf(
        "FEHLER: Gefunden wurden %s Libraries; erwartet werden %s (%s Bedingungen x %s Zeitpunkte x %s Replikate).",
        nrow(samples), expected_total, length(config$condition_levels),
        length(config$timepoint_levels), config$expected_replicates
    )
}

write.table(
    samples,
    config$samples_tsv,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)
log_message("Metadaten automatisch aus ", nrow(samples), " Libraries erzeugt.")

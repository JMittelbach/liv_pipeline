#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) stop("FEHLER: Dieses Skript mit Rscript ausführen.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
source(file.path(dirname(script_path), "lib", "common.R"))

context <- step_context()
config <- context$config
require_command(c("hisat2-build", "hisat2-inspect"))

build_index <- function(fasta, prefix) {
    require_nonempty_file(fasta)
    index_dir <- dirname(prefix)
    ensure_dir(index_dir)
    checksum_file <- file.path(index_dir, "reference_md5.txt")
    current_checksum <- unname(tools::md5sum(fasta))

    if (command_succeeds("hisat2-inspect", c("-s", prefix))) {
        require_nonempty_file(checksum_file)
        saved_checksum <- readLines(checksum_file, n = 1L, warn = FALSE)
        if (!identical(saved_checksum, current_checksum)) {
            stopf("FEHLER: Referenz wurde geändert; HISAT2-Index neu bauen in: %s", index_dir)
        }
        log_message("HISAT2-Index existiert bereits; überspringe: ", prefix)
        return(invisible(prefix))
    }

    log_message("Erzeuge HISAT2-Index: ", prefix)
    run_command("hisat2-build", c("-p", config$hisat2_build_threads, fasta, prefix))
    if (!command_succeeds("hisat2-inspect", c("-s", prefix))) {
        stopf("FEHLER: Neuer HISAT2-Index konnte nicht geprüft werden: %s", prefix)
    }
    writeLines(current_checksum, checksum_file)
    invisible(prefix)
}

# Build the small viral index first, then the much larger human index.
build_index(config$virus_fasta, config$virus_index_prefix)
build_index(config$human_fasta, config$human_index_prefix)
log_message("Beide HISAT2-Indizes sind bereit.")

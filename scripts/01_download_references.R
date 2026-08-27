#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) stop("FEHLER: Dieses Skript mit Rscript ausführen.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
source(file.path(dirname(script_path), "lib", "common.R"))

context <- step_context()
config <- context$config
require_command(c("curl", "gzip", "hisat2_extract_splice_sites.py"))
ensure_dir(config$virus_dir)
ensure_dir(config$human_dir)

download_file <- function(url, destination) {
    if (file.exists(destination) && file.info(destination)$size > 0) {
        log_message("Referenzdatei existiert bereits; überspringe: ", destination)
        return(invisible(destination))
    }
    if (file.exists(destination)) file.remove(destination)

    partial <- paste0(destination, ".part")
    run_command(
        "curl",
        c(
            "--location",
            "--fail",
            "--retry", "3",
            "--continue-at", "-",
            "--user-agent", "LIV-course-pipeline/1.0",
            "--output", partial,
            url
        )
    )
    require_nonempty_file(partial)
    if (!file.rename(partial, destination)) {
        stopf("FEHLER: Fertigen Download konnte nicht verschoben werden: %s", destination)
    }
    invisible(destination)
}

virus_base_url <- paste0(
    "https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi?id=",
    config$virus_accession,
    "&db=nuccore"
)
download_file(
    paste0(virus_base_url, "&report=fasta&retmode=text"),
    config$virus_fasta
)
download_file(
    paste0(virus_base_url, "&report=gff3&retmode=text"),
    config$virus_gff
)

human_base_url <- config$human_ftp_base

download_and_decompress <- function(url, destination) {
    if (file.exists(destination) && file.info(destination)$size > 0) {
        log_message("Referenzdatei existiert bereits; überspringe: ", destination)
        return(invisible(destination))
    }

    compressed_file <- paste0(destination, ".gz")
    download_file(url, compressed_file)
    if (!command_succeeds("gzip", c("-t", compressed_file))) {
        file.remove(compressed_file)
        download_file(url, compressed_file)
    }
    run_command("gzip", c("-t", compressed_file))
    decompressed_partial <- paste0(destination, ".part")
    run_command("gzip", c("-dc", compressed_file), stdout = decompressed_partial)
    require_nonempty_file(decompressed_partial)
    if (file.exists(destination)) file.remove(destination)
    if (!file.rename(decompressed_partial, destination)) {
        stopf("FEHLER: Entpackte Referenz konnte nicht erstellt werden: %s", destination)
    }
    file.remove(compressed_file)
    invisible(destination)
}

download_and_decompress(
    paste0(human_base_url, config$human_fasta_source),
    config$human_fasta
)
download_and_decompress(
    paste0(human_base_url, config$human_gtf_source),
    config$human_gtf
)

virus_header <- readLines(config$virus_fasta, n = 1L, warn = FALSE)
human_header <- readLines(config$human_fasta, n = 1L, warn = FALSE)
gff_lines <- readLines(config$virus_gff, warn = FALSE)
if (length(virus_header) != 1L ||
        !startsWith(virus_header, paste0(">", config$virus_accession))) {
    stopf("FEHLER: Heruntergeladene Virus-FASTA ist nicht %s.", config$virus_accession)
}
if (length(human_header) != 1L || !startsWith(human_header, ">")) {
    stop("FEHLER: Heruntergeladene Human-FASTA ist ungültig.", call. = FALSE)
}
require_nonempty_file(config$human_gtf)
if (!any(startsWith(gff_lines, "##gff-version"))) {
    stop("FEHLER: Heruntergeladene Virusannotation ist keine GFF3-Datei.", call. = FALSE)
}

# Convert NCBI exon, CDS, or gene features to the SAF format used by featureCounts.
data_lines <- gff_lines[nzchar(gff_lines) & !startsWith(gff_lines, "#")]
fields <- strsplit(data_lines, "\t", fixed = TRUE)
fields <- fields[lengths(fields) >= 9L]
feature_type <- vapply(fields, `[[`, character(1), 3L)

attribute_value <- function(attributes, key) {
    parts <- strsplit(attributes, ";", fixed = TRUE)[[1]]
    prefix <- paste0(key, "=")
    hit <- parts[startsWith(parts, prefix)]
    if (!length(hit)) return(NA_character_)
    utils::URLdecode(substring(hit[[1]], nchar(prefix) + 1L))
}

extract_ncbi_gene_id <- function(attributes) {
    dbxref <- attribute_value(attributes, "Dbxref")
    if (is.na(dbxref) || !grepl("GeneID:", dbxref, fixed = TRUE)) {
        return(NA_character_)
    }
    sub("^.*GeneID:([^,;]+).*$", "\\1", dbxref)
}

exon_fields <- fields[feature_type == "exon"]
exon_attributes <- vapply(exon_fields, `[[`, character(1), 9L)
exon_gene_id <- vapply(
    exon_attributes,
    extract_ncbi_gene_id,
    character(1)
)

if (length(exon_fields) && any(!is.na(exon_gene_id))) {
    use <- !is.na(exon_gene_id)
    count_fields <- exon_fields[use]
    attributes <- exon_attributes[use]
    gene_id <- exon_gene_id[use]
} else {
    # Some compact viral records, including AC_000008.1, contain CDS features
    # but no gene/exon rows. Repeated protein IDs represent split CDS segments.
    count_fields <- fields[feature_type == "CDS"]
    if (length(count_fields)) {
        attributes <- vapply(count_fields, `[[`, character(1), 9L)
        gene_id <- vapply(attributes, attribute_value, character(1), key = "protein_id")
        missing_id <- is.na(gene_id) | !nzchar(gene_id)
        gene_id[missing_id] <- vapply(
            attributes[missing_id],
            attribute_value,
            character(1),
            key = "Name"
        )
        missing_id <- is.na(gene_id) | !nzchar(gene_id)
        gene_id[missing_id] <- sub(
            "^cds-",
            "",
            vapply(
                attributes[missing_id],
                attribute_value,
                character(1),
                key = "ID"
            )
        )
    } else {
        # Final fallback for records that provide only whole-gene intervals.
        count_fields <- fields[feature_type == "gene"]
        if (!length(count_fields)) {
            stop("FEHLER: In der Virus-GFF3 wurden keine zählbaren Exon-, CDS- oder Gen-Features gefunden.", call. = FALSE)
        }
        attributes <- vapply(count_fields, `[[`, character(1), 9L)
        gene_id <- vapply(attributes, attribute_value, character(1), key = "ID")
        gene_id <- sub("^gene-", "", gene_id)
    }
}

gene_name <- vapply(attributes, attribute_value, character(1), key = "gene")
missing_name <- is.na(gene_name) | !nzchar(gene_name)
product_name <- vapply(attributes, attribute_value, character(1), key = "product")
use_product <- missing_name & !is.na(product_name) & nzchar(product_name)
gene_name[use_product] <- product_name[use_product]
missing_name <- is.na(gene_name) | !nzchar(gene_name)
gene_name[missing_name] <- gene_id[missing_name]

saf <- data.frame(
    GeneID = gene_id,
    Chr = vapply(count_fields, `[[`, character(1), 1L),
    Start = as.integer(vapply(count_fields, `[[`, character(1), 4L)),
    End = as.integer(vapply(count_fields, `[[`, character(1), 5L)),
    Strand = vapply(count_fields, `[[`, character(1), 7L),
    stringsAsFactors = FALSE
)
if (anyNA(saf)) {
    stop("FEHLER: Virus-GFF3 konnte nicht in SAF umgewandelt werden.", call. = FALSE)
}
virus_contig <- sub("[[:space:]].*$", "", substring(virus_header, 2L))
if (any(saf$Chr != virus_contig)) {
    stop("FEHLER: Virus-GFF3 und FASTA verwenden unterschiedliche Sequenznamen.", call. = FALSE)
}
write.table(saf, config$virus_saf, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(
    unique(data.frame(GeneID = gene_id, gene_name = gene_name)),
    config$virus_gene_map,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Known human splice sites improve host-read depletion for RNA-seq reads.
run_command(
    "hisat2_extract_splice_sites.py",
    config$human_gtf,
    stdout = config$human_splice_sites
)
require_nonempty_file(config$human_splice_sites)

log_message("Referenzen bereit unter: ", config$reference_dir)

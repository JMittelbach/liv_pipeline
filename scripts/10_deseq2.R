#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) stop("FEHLER: Dieses Skript mit Rscript ausführen.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
source(file.path(dirname(script_path), "lib", "common.R"))

context <- step_context()
config <- context$config
require_r_packages(c("DESeq2", "SummarizedExperiment", "ggplot2", "ggrepel"))
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(ggrepel))

samples <- read_samples(config)
rownames(samples) <- samples$sample_id
ensure_dir(config$counts_dir)
ensure_dir(config$deseq2_dir)

# Read a standard featureCounts table and align its columns to samples.tsv.
read_featurecounts <- function(path) {
    require_nonempty_file(path)
    featurecounts <- read.delim(
        path,
        comment.char = "#",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    annotation_columns <- c("Geneid", "Chr", "Start", "End", "Strand", "Length")
    if (!all(annotation_columns %in% names(featurecounts))) {
        stopf("FEHLER: Keine standardmäßige featureCounts-Tabelle: %s", path)
    }
    count_columns <- setdiff(names(featurecounts), annotation_columns)
    if (!length(count_columns)) stopf("FEHLER: Keine Count-Spalten gefunden in %s", path)

    count_matrix <- as.matrix(featurecounts[, count_columns, drop = FALSE])
    suppressWarnings(storage.mode(count_matrix) <- "numeric")
    if (any(!is.finite(count_matrix)) || any(count_matrix < 0) ||
            any(count_matrix != round(count_matrix))) {
        stopf("FEHLER: Counts müssen endliche, nicht-negative Ganzzahlen sein: %s", path)
    }
    gene_ids <- as.character(featurecounts$Geneid)
    if (anyNA(gene_ids) || any(!nzchar(gene_ids)) || anyDuplicated(gene_ids)) {
        stopf("FEHLER: Gen-IDs müssen nicht-leer und eindeutig sein: %s", path)
    }
    rownames(count_matrix) <- gene_ids

    count_sample_ids <- sub("\\.sorted\\.bam$", "", basename(count_columns))
    if (anyDuplicated(count_sample_ids) ||
            !setequal(count_sample_ids, samples$sample_id)) {
        stopf("FEHLER: featureCounts-Spalten passen nicht zu samples.tsv: %s", path)
    }
    count_matrix <- count_matrix[, match(samples$sample_id, count_sample_ids), drop = FALSE]
    colnames(count_matrix) <- samples$sample_id
    storage.mode(count_matrix) <- "integer"
    count_matrix
}

resolve_gene_names <- function(gene_ids, gene_names) {
    if (is.null(gene_names)) return(NULL)
    if (!is.null(names(gene_names))) return(unname(gene_names[gene_ids]))
    if (length(gene_names) != length(gene_ids)) {
        stopf("FEHLER: Der Vektor der Gennamen hat die falsche Länge.")
    }
    as.character(gene_names)
}

# Very small genomes can contain too few differently dispersed genes for a
# stable mean-dispersion trend. In that specific DESeq2 error case, use the
# gene-wise estimates recommended by DESeq2 and keep all other errors fatal.
fit_deseq_model <- function(dds, size_factor_type, test = "Wald", reduced = NULL) {
    tryCatch(
        {
            fitted <- if (identical(test, "LRT")) {
                DESeq(
                    dds,
                    test = "LRT",
                    reduced = reduced,
                    sfType = size_factor_type,
                    quiet = TRUE
                )
            } else {
                DESeq(dds, sfType = size_factor_type, quiet = TRUE)
            }
            metadata(fitted)$liv_gene_wise_dispersion <- FALSE
            fitted
        },
        error = function(condition) {
            expected_message <- paste(
                "all gene-wise dispersion estimates are within 2 orders",
                "of magnitude"
            )
            if (!grepl(expected_message, conditionMessage(condition), fixed = TRUE)) {
                stop(condition)
            }
            log_message(
                "DESeq2-Dispersionskurve nicht bestimmbar; ",
                "verwende die empfohlenen genweisen Schätzungen."
            )
            dds <- estimateSizeFactors(dds, type = size_factor_type)
            dds <- estimateDispersionsGeneEst(dds, quiet = TRUE)
            dispersions(dds) <- mcols(dds)$dispGeneEst
            fitted <- if (identical(test, "LRT")) {
                nbinomLRT(dds, reduced = reduced, quiet = TRUE)
            } else {
                nbinomWaldTest(dds, quiet = TRUE)
            }
            metadata(fitted)$liv_gene_wise_dispersion <- TRUE
            fitted
        }
    )
}

# Export matrices as simple tab-separated files for teaching and downstream tools.
write_count_matrix <- function(count_matrix, path, gene_names = NULL) {
    labels <- resolve_gene_names(rownames(count_matrix), gene_names)
    output <- data.frame(
        gene_id = rownames(count_matrix),
        check.names = FALSE,
        stringsAsFactors = FALSE
    )
    if (!is.null(labels)) output$gene_name <- labels
    output <- cbind(output, as.data.frame(count_matrix, check.names = FALSE))
    write.table(
        output,
        path,
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        na = "NA"
    )
}

write_result_table <- function(result, path, gene_names = NULL, make_deg = FALSE) {
    result <- as.data.frame(result)
    output <- data.frame(
        gene_id = rownames(result),
        check.names = FALSE,
        stringsAsFactors = FALSE
    )
    labels <- resolve_gene_names(rownames(result), gene_names)
    if (!is.null(labels)) output$gene_name <- labels
    output <- cbind(output, result)
    output <- output[order(output$pvalue, na.last = TRUE), , drop = FALSE]
    write.table(output, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    significant <- !is.na(output$padj) & output$padj < config$alpha
    write.table(
        output[significant, , drop = FALSE],
        sub("\\.tsv$", ".significant.tsv", path),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        na = "NA"
    )
    if (make_deg && all(c("log2FoldChange", "padj") %in% names(output))) {
        deg <- !is.na(output$padj) & output$padj < config$alpha &
            is.finite(output$log2FoldChange) &
            abs(output$log2FoldChange) >= config$deg_abs_log2fc
        deg_table <- output[deg, , drop = FALSE]
        write.table(
            deg_table,
            sub("\\.tsv$", ".DEG.tsv", path),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
        )
        write.table(
            deg_table[deg_table$log2FoldChange >= config$deg_abs_log2fc, , drop = FALSE],
            sub("\\.tsv$", ".DEG_up.tsv", path),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
        )
        write.table(
            deg_table[deg_table$log2FoldChange <= -config$deg_abs_log2fc, , drop = FALSE],
            sub("\\.tsv$", ".DEG_down.tsv", path),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
        )
    }
}

# Create a publication-friendly volcano plot with configurable cut-off lines.
write_volcano <- function(result, path, comparison_name, gene_names = NULL) {
    result <- as.data.frame(result)
    if (!all(c("log2FoldChange", "padj") %in% names(result))) return(invisible(NULL))
    labels <- resolve_gene_names(rownames(result), gene_names)
    if (is.null(labels)) labels <- rep(NA_character_, nrow(result))
    plot_data <- data.frame(
        gene_id = rownames(result),
        gene_name = labels,
        log2FoldChange = result$log2FoldChange,
        padj = result$padj,
        stringsAsFactors = FALSE
    )
    finite <- is.finite(plot_data$log2FoldChange) & is.finite(plot_data$padj)
    plot_data <- plot_data[finite, , drop = FALSE]
    if (!nrow(plot_data)) {
        log_message("Keine endlichen DESeq2-Ergebnisse für Volcano-Plot: ", comparison_name)
        return(invisible(NULL))
    }
    plot_data$neg_log10_padj <- -log10(pmax(plot_data$padj, .Machine$double.xmin))
    plot_data$category <- "Not significant"
    plot_data$category[plot_data$padj < config$alpha &
        plot_data$log2FoldChange >= config$deg_abs_log2fc] <- "Up"
    plot_data$category[plot_data$padj < config$alpha &
        plot_data$log2FoldChange <= -config$deg_abs_log2fc] <- "Down"

    # Label the strongest hits without requiring manual gene selection.
    plot_data$label <- plot_data$gene_name
    missing_label <- is.na(plot_data$label) | !nzchar(plot_data$label)
    plot_data$label[missing_label] <- plot_data$gene_id[missing_label]
    candidate_rows <- which(plot_data$category != "Not significant")
    if (!length(candidate_rows)) candidate_rows <- seq_len(nrow(plot_data))
    label_order <- candidate_rows[order(
        plot_data$padj[candidate_rows],
        -abs(plot_data$log2FoldChange[candidate_rows]),
        na.last = NA
    )]
    label_rows <- head(label_order, config$volcano_top_labels)

    plot <- ggplot(plot_data, aes(log2FoldChange, neg_log10_padj, colour = category)) +
        geom_point(size = 1.4, alpha = 0.72) +
        geom_vline(
            xintercept = c(-config$deg_abs_log2fc, config$deg_abs_log2fc),
            linetype = "dashed", colour = "grey45"
        ) +
        geom_hline(
            yintercept = -log10(config$alpha),
            linetype = "dashed", colour = "grey45"
        ) +
        scale_colour_manual(
            values = c("Down" = "#2C7BB6", "Not significant" = "grey70", "Up" = "#D7191C")
        ) +
        labs(
            title = comparison_name,
            subtitle = paste0(
                "DEG: padj < ", config$alpha,
                " and |log2FC| >= ", config$deg_abs_log2fc
            ),
            x = "log2 fold change",
            y = expression(-log[10](adjusted~italic(P))),
            colour = NULL
        ) +
        theme_minimal(base_size = 11) +
        theme(
            plot.title = element_text(face = "bold"),
            legend.position = "top",
            panel.grid.minor = element_blank()
        )
    if (length(label_rows)) {
        plot <- plot + geom_text_repel(
            data = plot_data[label_rows, , drop = FALSE],
            aes(label = label),
            size = 3,
            max.overlaps = config$volcano_top_labels,
            box.padding = 0.35,
            min.segment.length = 0,
            show.legend = FALSE
        )
    }
    ggsave(path, plot, width = 7.2, height = 5.8, units = "in", useDingbats = FALSE)
    # Keep a vector PDF for manuscripts and a 300-dpi PNG for slides/web reports.
    png_path <- sub("\\.pdf$", ".png", path)
    ggsave(
        png_path,
        plot,
        width = 7.2,
        height = 5.8,
        units = "in",
        dpi = 300
    )
    invisible(path)
}

assert_estimable_model <- function(formula, data, label) {
    model <- model.matrix(formula, data = data)
    model_rank <- qr(model)$rank
    if (model_rank < ncol(model)) {
        stopf(
            "FEHLER: Das %s-Modell ist nicht vollen Ranges. Kovariate ist vermutlich mit Bedingung/Zeitpunkt konfundiert: %s",
            label, paste(deparse(formula), collapse = " ")
        )
    }
    if (nrow(model) - model_rank <= 0L) {
        stopf("FEHLER: Das %s-Modell hat keine Residual-Freiheitsgrade.", label)
    }
    invisible(model)
}

run_deseq <- function(count_matrix, label, analysis_conditions,
                      contrasts, size_factor_type, gene_names = NULL) {
    output_dir <- file.path(config$deseq2_dir, label)
    tables_dir <- file.path(output_dir, "tables")
    plots_dir <- file.path(output_dir, "plots")
    ensure_dir(tables_dir)
    ensure_dir(plots_dir)

    # Remove direct-contrast files from earlier configurations so a rerun does
    # not leave obsolete timepoints or comparisons beside the current results.
    stale_contrast_files <- c(
        list.files(tables_dir, pattern = "_at_.*[.]tsv$", full.names = TRUE),
        list.files(
            plots_dir,
            pattern = "^(volcano_|MA_).+_at_.+[.](pdf|png)$",
            full.names = TRUE
        )
    )
    if (length(stale_contrast_files)) file.remove(stale_contrast_files)

    design_samples <- samples[
        samples$condition %in% analysis_conditions,
        ,
        drop = FALSE
    ]
    design_samples$condition <- factor(
        design_samples$condition,
        levels = analysis_conditions
    )
    design_samples$timepoint <- factor(
        design_samples$timepoint,
        levels = config$timepoint_levels
    )
    # Optional covariates are categorical blocking factors. They are never
    # inferred automatically because an incorrect batch term can remove signal.
    for (covariate in config$deseq_covariates) {
        design_samples[[covariate]] <- factor(design_samples[[covariate]])
        if (nlevels(design_samples[[covariate]]) < 2L) {
            stopf("FEHLER: Kovariate '%s' hat im %s-Zweig weniger als zwei Level.", covariate, label)
        }
    }
    observed <- with(design_samples, table(condition, timepoint))
    if (any(observed != config$expected_replicates)) {
        stopf("FEHLER: Das %s-DESeq2-Design ist unvollständig.", label)
    }
    selected_counts <- count_matrix[, rownames(design_samples), drop = FALSE]

    # A simple group factor gives one direct contrast for each condition/timepoint.
    group_levels <- unlist(lapply(
        analysis_conditions,
        function(condition) paste(condition, config$timepoint_levels, sep = "__")
    ))
    design_samples$group <- factor(
        interaction(design_samples$condition, design_samples$timepoint, sep = "__"),
        levels = group_levels
    )
    direct_formula <- reformulate(c(config$deseq_covariates, "group"))
    assert_estimable_model(direct_formula, design_samples, paste0(label, "-Direktvergleich"))
    dds <- DESeqDataSetFromMatrix(
        countData = selected_counts,
        colData = design_samples,
        design = direct_formula
    )
    keep <- rowSums(counts(dds) >= config$min_count) >= config$min_samples
    if (!any(keep)) stopf("FEHLER: Keine %s-Gene haben den Count-Filter bestanden.", label)
    dds <- fit_deseq_model(
        dds[keep, , drop = FALSE],
        size_factor_type = size_factor_type
    )
    dds_gene_names <- resolve_gene_names(rownames(dds), gene_names)

    design_export <- data.frame(
        sample_id = rownames(design_samples),
        condition = design_samples$condition,
        timepoint = design_samples$timepoint,
        replicate = design_samples$replicate,
        group = design_samples$group,
        check.names = FALSE
    )
    write.table(
        design_export,
        file.path(tables_dir, "design_samples.tsv"),
        sep = "\t", quote = FALSE, row.names = FALSE
    )

    # Each configured contrast is evaluated only at its selected timepoints.
    deg_summary <- list()
    for (contrast_config in contrasts) {
        numerator <- contrast_config$numerator
        denominator <- contrast_config$denominator
        if (!all(c(numerator, denominator) %in% analysis_conditions)) {
            stopf("FEHLER: Ungültiger %s-Kontrast: %s gegen %s", label, numerator, denominator)
        }
        for (timepoint in contrast_config$timepoints) {
            result_name <- paste0(numerator, "_vs_", denominator, "_at_", timepoint)
            result <- results(
                dds,
                contrast = c(
                    "group",
                    paste(numerator, timepoint, sep = "__"),
                    paste(denominator, timepoint, sep = "__")
                ),
                alpha = config$alpha
            )
            write_result_table(
                result,
                file.path(tables_dir, paste0(result_name, ".tsv")),
                dds_gene_names,
                make_deg = TRUE
            )
            write_volcano(
                result,
                file.path(plots_dir, paste0("volcano_", result_name, ".pdf")),
                result_name,
                dds_gene_names
            )
            pdf(file.path(plots_dir, paste0("MA_", result_name, ".pdf")))
            plotMA(result, alpha = config$alpha, main = result_name)
            dev.off()

            result_data <- as.data.frame(result)
            deg <- !is.na(result_data$padj) & result_data$padj < config$alpha &
                is.finite(result_data$log2FoldChange) &
                abs(result_data$log2FoldChange) >= config$deg_abs_log2fc
            deg_summary[[result_name]] <- data.frame(
                comparison = result_name,
                tested_genes = nrow(result_data),
                deg_total = sum(deg),
                deg_up = sum(deg & result_data$log2FoldChange >= config$deg_abs_log2fc),
                deg_down = sum(deg & result_data$log2FoldChange <= -config$deg_abs_log2fc),
                stringsAsFactors = FALSE
            )
        }
    }
    if (length(deg_summary)) {
        write.table(
            do.call(rbind, deg_summary),
            file.path(tables_dir, "DEG_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE
        )
    }

    interaction_full_formula <- reformulate(
        c(config$deseq_covariates, "condition * timepoint")
    )
    interaction_reduced_formula <- reformulate(
        c(config$deseq_covariates, "condition", "timepoint")
    )
    model_lines <- c(
        paste0("direct_model\t", paste(deparse(direct_formula), collapse = " ")),
        paste0("covariates_used\t", if (length(config$deseq_covariates)) {
            paste(config$deseq_covariates, collapse = ",")
        } else {
            "none"
        }),
        paste0("interaction_lrt_enabled\t", config$run_interaction_lrt),
        paste0("interaction_full_model\t", paste(deparse(interaction_full_formula), collapse = " ")),
        paste0("interaction_reduced_model\t", paste(deparse(interaction_reduced_formula), collapse = " "))
    )
    writeLines(model_lines, file.path(tables_dir, "DESeq2_models.txt"))

    # The optional interaction LRT tests whether condition effects change over time.
    dds_lrt <- NULL
    if (isTRUE(config$run_interaction_lrt)) {
        assert_estimable_model(
            interaction_full_formula,
            design_samples,
            paste0(label, "-Interaktions-LRT")
        )
        dds_lrt <- DESeqDataSetFromMatrix(
            countData = selected_counts[keep, , drop = FALSE],
            colData = design_samples,
            design = interaction_full_formula
        )
        dds_lrt <- fit_deseq_model(
            dds_lrt,
            size_factor_type = size_factor_type,
            test = "LRT",
            reduced = interaction_reduced_formula
        )
        lrt_result <- results(dds_lrt, alpha = config$alpha)
        write_result_table(
            lrt_result,
            file.path(tables_dir, "global_condition_by_timepoint_LRT.tsv"),
            resolve_gene_names(rownames(lrt_result), gene_names)
        )
    } else {
        stale_lrt_files <- c(
            file.path(tables_dir, "global_condition_by_timepoint_LRT.tsv"),
            file.path(tables_dir, "global_condition_by_timepoint_LRT.significant.tsv"),
            file.path(output_dir, "dds_interaction_lrt.rds")
        )
        file.remove(stale_lrt_files[file.exists(stale_lrt_files)])
    }

    write_count_matrix(
        counts(dds, normalized = TRUE),
        file.path(tables_dir, "normalized_counts.tsv"),
        dds_gene_names
    )
    write.table(
        data.frame(sample_id = colnames(dds), size_factor = sizeFactors(dds)),
        file.path(tables_dir, "size_factors.tsv"),
        sep = "\t", quote = FALSE, row.names = FALSE
    )

    gene_wise_only <- isTRUE(metadata(dds)$liv_gene_wise_dispersion)
    # A log2 normalized transform remains available when no dispersion trend
    # exists; otherwise use the usual variance-stabilizing transformation.
    vst_data <- if (gene_wise_only) {
        normTransform(dds)
    } else {
        varianceStabilizingTransformation(dds, blind = FALSE)
    }
    if (nrow(vst_data) >= 2L) {
        pdf(file.path(plots_dir, "PCA_samples.pdf"), width = 7, height = 5)
        print(plotPCA(
            vst_data,
            intgroup = c("condition", "timepoint"),
            ntop = min(500L, nrow(vst_data))
        ))
        dev.off()
    }
    pdf(file.path(plots_dir, "dispersion_estimates.pdf"))
    if (gene_wise_only) {
        normalized_means <- rowMeans(counts(dds, normalized = TRUE))
        plot(
            normalized_means,
            dispersions(dds),
            log = "xy",
            pch = 16,
            cex = 0.65,
            col = "#2C7BB6",
            xlab = "Mean normalized count",
            ylab = "Gene-wise dispersion",
            main = "Gene-wise dispersion estimates"
        )
    } else {
        plotDispEsts(dds)
    }
    dev.off()

    saveRDS(dds, file.path(output_dir, "dds_group.rds"))
    if (!is.null(dds_lrt)) {
        saveRDS(dds_lrt, file.path(output_dir, "dds_interaction_lrt.rds"))
    }
    log_message(label, "-DESeq2-Analyse abgeschlossen: ", output_dir)
}

human_counts <- read_featurecounts(file.path(config$counts_dir, "human_gene_counts.txt"))
virus_counts <- read_featurecounts(file.path(config$counts_dir, "virus_gene_counts.txt"))

gene_map <- read.delim(
    config$virus_gene_map,
    stringsAsFactors = FALSE,
    check.names = FALSE
)
if (!all(c("GeneID", "gene_name") %in% names(gene_map))) {
    stopf("FEHLER: Virus-Genkarte muss GeneID- und gene_name-Spalten enthalten.")
}
virus_gene_names <- setNames(as.character(gene_map$gene_name), gene_map$GeneID)

# Keep complete raw matrices, including samples excluded from a specific DE branch.
write_count_matrix(
    human_counts,
    file.path(config$counts_dir, "human_raw_counts_all_samples.tsv")
)
write_count_matrix(
    virus_counts,
    file.path(config$counts_dir, "virus_raw_counts_all_samples.tsv"),
    virus_gene_names
)

run_deseq(
    human_counts,
    "human",
    config$human_analysis_conditions,
    config$human_contrasts,
    config$human_size_factor_type
)
run_deseq(
    virus_counts,
    "virus",
    config$virus_analysis_conditions,
    config$virus_contrasts,
    config$virus_size_factor_type,
    virus_gene_names
)

capture.output(sessionInfo(), file = file.path(config$deseq2_dir, "sessionInfo.txt"))
log_message("Human- und Virus-DESeq2-Analysen abgeschlossen: ", config$deseq2_dir)

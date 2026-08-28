#!/usr/bin/env Rscript

file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_argument) != 1L) {
    stop("FEHLER: Dieses Skript mit Rscript oder als ./run_pipeline.R ausführen.", call. = FALSE)
}
runner_path <- normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
project_dir <- dirname(runner_path)
source(file.path(project_dir, "scripts", "lib", "common.R"))

step_names <- c(
    "00_prepare_metadata.R",
    "00_validate_inputs.R",
    "01_download_references.R",
    "02_build_indexes.R",
    "03_fastqc_raw.R",
    "04_trim_fastp.R",
    "05_filter_human.R",
    "06_fastqc_nonhuman.R",
    "07_align_virus.R",
    "08_alignment_qc.R",
    "09_featurecounts.R",
    "10_deseq2.R",
    "11_multiqc.R",
    "12_results_guide.R"
)
rscript <- file.path(R.home("bin"), "Rscript")

# One command runs every step in a fresh R process and stops on the first error.
for (step_name in step_names) {
    step_path <- file.path(project_dir, "scripts", step_name)
    require_nonempty_file(step_path)
    log_message("Schritt: ", step_name)
    tryCatch(
        # Keep R-level errors visible; individual external tools stay quiet by default.
        run_command(rscript, c("--vanilla", step_path), stdout = "", stderr = ""),
        error = function(condition) {
            stopf("FEHLER in Schritt %s: %s", step_name, conditionMessage(condition))
        }
    )
}

config <- load_config(project_dir)
log_message("Pipeline erfolgreich beendet. Ergebnisse: ", config$results_dir)

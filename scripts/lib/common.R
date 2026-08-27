current_script_path <- function() {
    file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (length(file_arg) != 1L) {
        stop("FEHLER: Der Pfad des aktuellen R-Skripts konnte nicht ermittelt werden.", call. = FALSE)
    }
    normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)
}

load_config <- function(project_dir) {
    config_env <- new.env(parent = baseenv())
    config_env$PROJECT_DIR <- project_dir
    parameters_file <- file.path(project_dir, "config", "parameters.R")
    if (!file.exists(parameters_file)) {
        stopf("FEHLER: Zentrale Parameterdatei nicht gefunden: %s", parameters_file)
    }
    sys.source(parameters_file, envir = config_env)
    if (!exists("config", envir = config_env, inherits = FALSE)) {
        stopf("FEHLER: Die Parameterdatei muss eine Liste namens config definieren: %s", parameters_file)
    }
    config_env$config
}

step_context <- function() {
    script_dir <- dirname(current_script_path())
    project_dir <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
    list(
        script_dir = script_dir,
        project_dir = project_dir,
        config = load_config(project_dir)
    )
}

log_message <- function(...) {
    message(sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste0(...)))
}

stopf <- function(format, ...) {
    stop(sprintf(format, ...), call. = FALSE)
}

require_command <- function(commands) {
    missing <- commands[!nzchar(Sys.which(commands))]
    if (length(missing) > 0L) {
        stopf(
            "FEHLER: Fehlende Programme: %s. Bitte 'conda activate LIV' ausführen und setup.sh prüfen.",
            paste(missing, collapse = ", ")
        )
    }
}

require_r_packages <- function(packages) {
    available <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
    if (any(!available)) {
        stopf(
            "FEHLER: Fehlende R-Pakete: %s. Bitte 'conda activate LIV' ausführen und setup.sh erneut starten.",
            paste(packages[!available], collapse = ", ")
        )
    }
}

require_nonempty_file <- function(path) {
    info <- file.info(path)
    if (!file.exists(path) || file.access(path, 4L) != 0L ||
            is.na(info$size) || info$size == 0) {
        stopf("FEHLER: Datei fehlt, ist nicht lesbar oder leer: %s", path)
    }
    invisible(path)
}

ensure_dir <- function(path) {
    if (!dir.exists(path) && !dir.create(path, recursive = TRUE)) {
        stopf("FEHLER: Verzeichnis konnte nicht angelegt werden: %s", path)
    }
    invisible(path)
}

resolve_project_path <- function(path, project_dir) {
    expanded_path <- path.expand(path)
    is_absolute <- grepl("^/", expanded_path) ||
        grepl("^[A-Za-z]:[/\\\\]", expanded_path)
    if (is_absolute) expanded_path else file.path(project_dir, expanded_path)
}

read_samples <- function(config) {
    read.delim(
        config$samples_tsv,
        stringsAsFactors = FALSE,
        check.names = FALSE,
        colClasses = "character"
    )
}

sample_fastq_paths <- function(samples, project_dir) {
    list(
        r1 = vapply(samples$fastq_r1, resolve_project_path, character(1), project_dir),
        r2 = vapply(samples$fastq_r2, resolve_project_path, character(1), project_dir)
    )
}

command_path <- function(command) {
    if (grepl("/", command, fixed = TRUE)) {
        if (!file.exists(command) || file.access(command, 1L) != 0L) {
            stopf("FEHLER: Programm fehlt oder ist nicht ausführbar: %s", command)
        }
        return(command)
    }

    path <- unname(Sys.which(command))
    if (!nzchar(path)) {
        stopf("FEHLER: Programm nicht gefunden: %s", command)
    }
    path
}

exit_status <- function(result) {
    if (is.numeric(result) && length(result) == 1L) {
        return(as.integer(result))
    }
    status <- attr(result, "status")
    if (is.null(status)) 0L else as.integer(status)
}

run_command <- function(command, args = character(), stdout = FALSE, stderr = FALSE) {
    executable <- command_path(command)
    args <- as.character(args)
    caller_config <- tryCatch(
        get("config", envir = parent.frame()),
        error = function(condition) NULL
    )
    if (is.list(caller_config) && isTRUE(caller_config$verbose_commands)) {
        if (identical(stdout, FALSE)) stdout <- ""
        if (identical(stderr, FALSE)) stderr <- ""
    }
    quoted_args <- vapply(args, shQuote, character(1))
    result <- system2(
        executable,
        quoted_args,
        stdout = stdout,
        stderr = stderr,
        wait = TRUE
    )
    status <- exit_status(result)
    if (status != 0L) {
        stopf("FEHLER: Programm '%s' ist mit Exit-Code %s fehlgeschlagen.", command, status)
    }
    invisible(status)
}

command_succeeds <- function(command, args = character()) {
    tryCatch(
        {
            executable <- command_path(command)
            quoted_args <- vapply(as.character(args), shQuote, character(1))
            result <- suppressWarnings(system2(
                executable,
                quoted_args,
                stdout = FALSE,
                stderr = FALSE,
                wait = TRUE
            ))
            exit_status(result) == 0L
        },
        error = function(condition) FALSE
    )
}

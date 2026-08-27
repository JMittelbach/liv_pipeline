#!/usr/bin/env bash
set -Eeuo pipefail

PROJECT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
ENV_FILE="$PROJECT_DIR/environment.yml"
ENV_NAME="LIV"

if [[ ! -f "$ENV_FILE" ]]; then
    printf 'FEHLER: environment.yml wurde nicht gefunden: %s\n' "$ENV_FILE" >&2
    exit 1
fi

if ! command -v conda >/dev/null 2>&1; then
    printf 'FEHLER: conda wurde nicht gefunden.\n\n' >&2
    if command -v brew >/dev/null 2>&1; then
        printf 'Homebrew ist vorhanden. Optional installieren mit:\n' >&2
        printf '  brew install --cask miniforge\n' >&2
        printf 'Der offizielle Miniforge-Installer ist ebenfalls möglich und oft robuster.\n' >&2
    else
        printf 'Installiere zuerst Miniforge/Miniconda und öffne danach ein neues Terminal.\n' >&2
        printf 'Homebrew ist ebenfalls nicht installiert; optional: https://brew.sh\n' >&2
    fi
    printf 'Danach ggf. einmalig: conda init zsh\n' >&2
    exit 1
fi

if ! conda env list >/dev/null 2>&1; then
    printf 'FEHLER: conda ist gefunden, aber nicht korrekt initialisiert.\n' >&2
    printf 'Bitte "conda init zsh" ausführen, ein neues Terminal öffnen und setup.sh erneut starten.\n' >&2
    exit 1
fi

if [[ "$(uname -s)" == "Darwin" && "$(uname -m)" == "arm64" ]]; then
    printf 'Apple Silicon erkannt; verwende die aufgelösten conda-Pakete für arm64.\n'
    printf 'Falls ein Bioconda-Paket nicht verfügbar ist, siehe den Apple-Silicon-Hinweis im README.\n'
fi

print_conda_failure_hint() {
    printf 'FEHLER: Die Umgebung %s konnte nicht eingerichtet werden.\n' "$ENV_NAME" >&2
    printf 'Prüfe Internetzugang, conda-Initialisierung und Paketverfügbarkeit für deine Plattform.\n' >&2
    printf 'Bei "NoWritableEnvsDirError": conda envs-Verzeichnis ist nicht beschreibbar;\n' >&2
    printf 'Miniforge für den eigenen Benutzer installieren oder einen beschreibbaren envs_dirs-Pfad konfigurieren.\n' >&2
}

if conda env list | awk -v name="$ENV_NAME" '$1 == name { found = 1 } END { exit !found }'; then
    printf 'Aktualisiere conda-Umgebung %s ...\n' "$ENV_NAME"
    if ! conda env update --name "$ENV_NAME" --file "$ENV_FILE" --prune; then
        print_conda_failure_hint
        exit 1
    fi
else
    printf 'Erzeuge conda-Umgebung %s ...\n' "$ENV_NAME"
    if ! conda env create --file "$ENV_FILE" --yes; then
        print_conda_failure_hint
        exit 1
    fi
fi

printf '\nSetup abgeschlossen. Danach ausführen:\n\n  conda activate %s\n  ./run_pipeline.R\n\n' "$ENV_NAME"
printf 'Falls die Aktivierung nicht funktioniert: conda init zsh ausführen und ein neues Terminal öffnen.\n'

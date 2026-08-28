# Host–virus bulk RNA-seq course pipeline

Diese Pipeline verarbeitet den synthetischen Pflanzenvirus-Kursdatensatz von
der Rohsequenz bis zu Count-Matrizen, DESeq2-Ergebnissen und Volcano-Plots.
Sie ist so vorbereitet, dass Personen ohne Bioinformatik-Vorkenntnisse nur die
FASTQ-Dateien kopieren, einmal die Umgebung einrichten und anschließend einen
Befehl starten müssen.

Die 48 gepaarten `*.fastq.gz`-Dateien gehören direkt nach `data/raw/`. Die
Dateinamen werden dort von `00_prepare_metadata.R` lokal gelesen und in eine
automatisch erzeugte `metadata/samples.tsv` übersetzt. Diese Tabelle und die
FASTQ-Dateien sind absichtlich von Git ausgeschlossen: Das öffentliche
Repository enthält keine individuellen Sequenzdateinamen oder Sequenzdaten.
Die Dateien bitte nicht umbenennen. Erwartet wird dieses allgemeine Muster:

```text
<pool>_R<replicate>_<timepoint>_<condition>_S<library>_R<mate>_001.fastq.gz
```

Dabei ist `<mate>` entweder `1` oder `2`; jedes R1 braucht genau ein passendes
R2. Für die mitgelieferten Kursdaten sind vier Bedingungen, zwei Zeitpunkte
und je drei Replikate vorgesehen. Die eigentliche Metadatentabelle bleibt nur
auf dem eigenen Rechner und wird bei jedem Lauf neu erzeugt.

## Ablauf

```mermaid
flowchart TD
    A[data/raw: 48 FASTQ files] --> B[00_prepare_metadata.R<br/>metadata locally from filenames]
    B --> C[00_validate_inputs.R<br/>check pairs, gzip, design]
    C --> D[01_download_references.R<br/>NCBI virus + GRCh38 human]
    D --> E[02_build_indexes.R<br/>HISAT2 human and virus indices]
    E --> F[03_fastqc_raw.R]
    F --> G[04_trim_fastp.R<br/>adapters and quality filtering]
    G --> H[05_filter_human.R<br/>HISAT2 against GRCh38]
    H --> I[Human BAMs<br/>retained for host counts]
    H --> J[Non-human FASTQs<br/>both mates unmapped]
    J --> K[06_fastqc_nonhuman.R]
    K --> L[07_align_virus.R<br/>HISAT2 against AC_000008.1]
    I --> M[08_alignment_qc.R<br/>human + virus BAM QC]
    L --> M
    M --> N[09_featurecounts.R<br/>human GTF + viral SAF counts]
    N --> O[10_deseq2.R<br/>human + viral matrices and DE]
    O --> P[11_multiqc.R<br/>combined QC report]
```

Kurz gesagt: Zuerst werden die Dateipaare geprüft, anschließend werden
Adapter/Qualität bereinigt, menschliche Reads herausgefiltert, die übrigen
Reads gegen die Virusreferenz gemappt und beide Count-Matrizen erstellt.
DESeq2 vergleicht danach die vorher festgelegten Bedingungen pro Zeitpunkt.

## Beide Referenzen

`01_download_references.R` lädt und legt beide Referenzen unter
`data/reference/` ab:

- Virus: `AC_000008.1` als FASTA und GFF3 über NCBI. Die dort vorhandenen
  CDS-Abschnitte werden anhand ihrer Protein-IDs in die SAF-Datei
  `AC_000008.1.saf` für featureCounts umgewandelt.
- Human: `GCF_000001405.40` / GRCh38.p14 als komprimierte FASTA- und GTF-Datei
  vom NCBI-FTP-Server. Beide Dateien werden entpackt; aus dem GTF wird auch
  eine HISAT2-Spleißstellen-Datei erzeugt.

`02_build_indexes.R` baut danach den Humanindex und den Virusindex. Die
Referenz-Prüfsummen werden gespeichert; bei einer späteren Änderung wird der
Lauf gestoppt, statt einen alten Index mit einer neuen Referenz zu mischen.

Die Accession [AC_000008.1](https://www.ncbi.nlm.nih.gov/nuccore/AC_000008.1)
ist Human adenovirus 5. Für die Host-Depletion wird GRCh38 verwendet.

## Zentrale Parameter

Alle editierbaren Einstellungen stehen in [`config/parameters.R`](config/parameters.R); die einzelnen
R-Skripte enthalten keine getrennten Kopien dieser Werte. Für den hier
vorgesehenen Datensatz müssen Nutzer diese Datei normalerweise nicht ändern:
FASTQs nach `data/raw/` kopieren genügt. Für einen anderen Versuchsaufbau
können dort Bedingungen, Zeitpunkte, Replikate, Referenzen, Threads und
DE-Kontraste zentral geändert werden. `metadata/samples.tsv` wird immer vom
ersten Pipeline-Schritt erzeugt und sollte nicht von Hand editiert werden.

Die empfohlenen Defaults für diesen Kursdatensatz sind bereits eingetragen.
Typische Änderungen sind `threads`, `strandedness`, Qualitäts-/Längenschwellen,
DE-Kontraste und die DEG-Grenzen; die abgeleiteten Referenz- und Ergebnis-Pfade
werden darunter automatisch aus diesen Werten gebaut.

Die speicherintensiven Schritte sind für ungefähr 24 GB verfügbaren RAM
konfiguriert: HISAT2 verwendet Memory-Mapped-Indizes, `samtools sort` höchstens
`1G` pro Thread und der Indexbau läuft mit sechs Threads. Die Verarbeitung läuft
pro Schritt und pro Sample nacheinander; das ist eine praktische Obergrenze,
aber keine harte Betriebssystem-Garantie. Bei weniger verfügbarem RAM `threads`
und `samtools_sort_memory` in der Parameterdatei weiter reduzieren.

| Parameter | Standard | Bedeutung |
|---|---:|---|
| `threads` | `8L` | CPU-Threads für FastQC, fastp, HISAT2, samtools und featureCounts |
| `ram_budget_gb` | `24L` | Planungsbudget für speicherintensive Schritte |
| `samtools_sort_memory` | `1G` | Speicherpuffer pro samtools-Sortierthread; mit 8 Threads ca. 8 GB je aktivem Sortierlauf |
| `hisat2_build_threads` | `6L` | Threads für den speicherintensiven Indexbau |
| `hisat2_memory_map` | `TRUE` | HISAT2 lädt Indizes speicherschonend per Memory-Mapping |
| `verbose_commands` | `FALSE` | bei `TRUE` werden Tool-Ausgaben für Fehlersuche sichtbar |
| `verbose_samples` | `FALSE` | bei `TRUE` werden einzelne Sample-Namen geloggt |
| `fastp_quality` | `20L` | Mindest-Phred-Qualität |
| `fastp_min_length` | `30L` | Mindestlänge nach fastp |
| `strandedness` | `0L` | featureCounts: 0 unstranded, 1 forward, 2 reverse |
| `condition_levels` | `mock_infected`, `WT`, `UBM2`, `UBM5` | erwartete Bedingungen |
| `timepoint_levels` | `08hpi`, `24hpi` | erwartete Zeitpunkte |
| `expected_replicates` | `3L` | Replikate pro Bedingung und Zeitpunkt |
| `virus_accession` | `AC_000008.1` | NCBI-Virusreferenz für Download und HISAT2 |
| `human_assembly` | `GCF_000001405.40` | Host-Assembly-ID; Quellenfelder in `parameters.R` gemeinsam ändern |
| `human_ftp_base` / `*_source` | GRCh38.p14 NCBI-FTP | Host-FASTA/GTF-Quelle; bei anderer Assembly gemeinsam anpassen |
| `deseq_covariates` | leer | optionale bekannte Blockfaktoren; `replicate` nur bei tatsächlich gepaarten Blöcken verwenden |
| `run_interaction_lrt` | `TRUE` | globaler Test, ob sich Bedingungseffekte zwischen Zeitpunkten ändern |
| `virus_analysis_conditions` | `WT`, `UBM2`, `UBM5` | Virus-DE-Bedingungen; Mock bleibt in der Rohmatrix |
| `virus_contrasts` | UBM2/UBM5 gegen WT bei 08/24 hpi | explizite Virusvergleiche samt Zeitpunkten |
| `human_analysis_conditions` | alle vier Bedingungen | Bedingungen für die Host-DESeq2-Modellierung |
| `human_contrasts` | gegen Mock sowie UBM2/UBM5 gegen WT bei 08/24 hpi | explizite Humanvergleiche samt Zeitpunkten |
| `min_count` | `10L` | Count-Filter für DESeq2 |
| `min_samples` | `3L` | Anzahl Samples für den Count-Filter |
| `alpha` | `0.05` | Signifikanzniveau |
| `deg_abs_log2fc` | `1.0` | zusätzlicher Effektgrößenfilter für DEG-Listen/Volcano-Farben |
| `volcano_top_labels` | `10L` | Anzahl automatisch beschrifteter Top-Gene pro Volcano-Plot |
| `human_size_factor_type` | `ratio` | Standard-DESeq2-Normalisierung für Host-Counts |
| `virus_size_factor_type` | `poscounts` | robuste DESeq2-Normalisierung für sparse virale Counts |

### Gewünschte Vergleiche auswählen

Die gelieferten Dateinamen enthalten **zwei** Zeitpunkte: `08hpi` und `24hpi`.
Es gibt in der aktuell beschriebenen Dateiliste keinen dritten Zeitpunkt. Falls
später tatsächlich ein dritter Zeitpunkt geliefert wird, muss er zu
`timepoint_levels` ergänzt werden und für jede Bedingung drei vollständige
R1/R2-Replikate besitzen.

Jeder DE-Vergleich steht ausdrücklich mit Zähler, Nenner und Zeitpunkt in
`parameters.R`. Beispielsweise führt diese Einstellung nur den viralen
Vergleich UBM2 gegen WT bei 08hpi aus:

```r
virus_contrasts = list(
    list(
        numerator = "UBM2",
        denominator = "WT",
        timepoints = "08hpi"
    )
)
```

`numerator = "UBM2"` bedeutet: Ein positiver log2-Fold-Change ist in UBM2
höher als in WT. Mehrere Zeitpunkte können mit
`timepoints = c("08hpi", "24hpi")` angegeben werden. Die Humanvergleiche
werden genauso unter `human_contrasts` eingestellt. Ungültige Bedingungen,
Zeitpunkte oder doppelte Kontraste stoppen die Pipeline mit einer deutschen
Fehlermeldung.

### Verwendetes statistisches Modell und mögliche Störfaktoren

Für die direkten Vergleiche verwendet DESeq2 das Modell
`~ deseq_covariates + group`. `group` ist intern die Kombination aus Bedingung
und Zeitpunkt. Dadurch wird beispielsweise UBM2 gegen WT **innerhalb von
08hpi** verglichen; 08hpi und 24hpi werden dabei nicht vermischt.

Zusätzlich testet der optionale Interaktions-LRT:

```text
full:    ~ deseq_covariates + condition * timepoint
reduced: ~ deseq_covariates + condition + timepoint
```

Dieser globale Test fragt, ob sich der Effekt einer Bedingung zwischen den
Zeitpunkten verändert. Die tatsächlich verwendeten Formeln werden für Human
und Virus jeweils als `DESeq2_models.txt` mit den Ergebnissen gespeichert.

Aus den derzeitigen Dateinamen sind nur `condition`, `timepoint` und
`replicate` als biologische Metadaten sicher ableitbar. Standardmäßig wird
**keine** zusätzliche Kovariate verwendet. `replicate` bezeichnet zunächst nur
die drei biologischen Wiederholungen. Nur wenn Replikat 1, 2 und 3 wirklich
dieselben gepaarten Versuchstage, Pflanzen oder Blöcke über alle Gruppen hinweg
kennzeichnen, darf `deseq_covariates = "replicate"` gesetzt werden. Die Pipeline
prüft dann automatisch, ob das Modell noch schätzbar oder vollständig
konfundiert ist.

RUV-Faktoren sind nicht enthalten. RUV ist keine Information, die zuverlässig
aus einem FASTQ-Dateinamen abgeleitet werden kann, und benötigt geeignete
Negativkontrollgene oder eine begründete Replikatstruktur. Unbelegte versteckte
Faktoren könnten echte Virus- oder Mutanteneffekte entfernen. Pool- und
`S`-Nummern werden deshalb ebenfalls nicht automatisch als Batchvariablen
modelliert: Pool ist in diesen Namen an Versuchsgruppen gekoppelt und die
`S`-Nummer ist für jede Library eindeutig.

`05_filter_human.R` erzeugt zwei verwertbare Ergebnisse: Es schreibt FASTQ-Paare,
bei denen beide Mates auf GRCh38 ungemappt sind, für die Virus-Analyse, und
behält zusätzlich pro Library ein koordinatensortiertes Human-BAM für die
Host-Count-Matrix. Temporäre SAM/BAM-Dateien werden nach der Filterung gelöscht;
die ursprünglichen Reads in `data/raw/` bleiben unverändert.

`09_featurecounts.R` erzeugt daraus `results/counts/human_gene_counts.txt` (GTF)
und `results/counts/virus_gene_counts.txt` (SAF). `10_deseq2.R` exportiert die
vollständigen Rohmatrizen `human_raw_counts_all_samples.tsv` und
`virus_raw_counts_all_samples.tsv`. Beide Matrizen enthalten alle 24 Libraries,
einschließlich der Mock-Samples. Danach laufen zwei getrennte DESeq2-Zweige:

- `results/deseq2/human/`: Host-DE mit allen vier Bedingungen; WT, UBM2 und UBM5
  werden jeweils gegen `mock_infected` sowie zusätzlich UBM2/UBM5 gegen WT
  getestet (jeweils bei 08hpi und 24hpi).
- `results/deseq2/virus/`: Virus-DE aus den nicht-humanen Reads; UBM2 und UBM5
  werden gegen WT getestet (jeweils bei 08hpi und 24hpi). Mock bleibt in der
  vollständigen Matrix, ist aber kein Virus-DE-Kontrast.

Die `*.tsv`-Tabellen in den jeweiligen `tables/`-Ordnern sind die direkt
weiterverwendbaren DESeq2-Ergebnisse; `*.significant.tsv` enthält die Zeilen
mit `padj < alpha`. Die strengere `*.DEG.tsv`-Liste verwendet zusätzlich
`abs(log2FoldChange) >= deg_abs_log2fc`; getrennte `*.DEG_up.tsv`- und `*.DEG_down.tsv`
Listen sowie `DEG_summary.tsv` werden ebenfalls geschrieben. Für jeden direkten
Kontrast erzeugt `plots/` einen MA-Plot sowie einen beschrifteten, vektorbasierten
Volcano-PDF (plus 300-dpi-PNG) mit den gleichen Grenzlinien. `padj < 0.05` und `|log2FC| >= 1` sind transparente
Lehr-Standardwerte und sollten für eine echte Studie vorab biologisch begründet
und im Methodenabschnitt festgelegt werden. Die normalisierten Matrizen liegen je Zweig in
`normalized_counts.tsv`.

Bei sehr kleinen Genomen kann DESeq2 manchmal keine stabile gemeinsame
Dispersionskurve bestimmen. In genau diesem dokumentierten Spezialfall
verwendet die Pipeline automatisch die von DESeq2 empfohlenen genweisen
Dispersionsschätzungen und meldet dies in der Konsole. Andere DESeq2-Fehler
werden weiterhin nicht verborgen, sondern stoppen den Lauf.

## Was für eine Publikation noch geprüft werden muss

Technische QC, Trimming, Human-Depletion, beide Alignments, Count-Matrizen,
DESeq2, PCA/Dispersion, MA-/Volcano-Plots und MultiQC sind enthalten. Vor einer
Publikation sollten zusätzlich bekannte Batch- oder Library-Kovariaten im Design
modelliert, Ausreißer anhand vorab definierter Regeln dokumentiert, die
Virus-/Host-Annotation fachlich verifiziert und bei Bedarf funktionelle
Enrichment-Analysen sowie eine unabhängige Validierung ergänzt werden. Dafür
enthält die Sample-Tabelle derzeit keine Batch-Spalte.

Die Konsole bleibt standardmäßig übersichtlich: Es werden nur Pipeline-Schritte
und Abschlussmeldungen angezeigt. Bei einem Fehler stehen die wichtigsten
Hinweise auf Deutsch da; für detaillierte Tool-Ausgaben kann vorübergehend
`verbose_commands = TRUE` in `config/parameters.R` gesetzt werden.

## Für Nicht-Bioinformatiker: genau diese Schritte auf dem Mac

### 1. Git einmalig installieren

Git ist das Programm, mit dem das öffentliche Projekt heruntergeladen wird.
Auf einem Mac kann Git über die Apple Command Line Tools installiert werden:

```bash
xcode-select --install
git --version
```

Falls macOS meldet, dass die Werkzeuge bereits vorhanden sind, ist dieser
Schritt erledigt. Homebrew ist für die Pipeline nicht erforderlich.

### 2. Das öffentliche Projekt klonen

Im Terminal in den Ordner wechseln, in dem das Projekt liegen soll, und dann:

```bash
git clone https://github.com/JMittelbach/liv_pipeline.git
cd liv_pipeline
```

`git clone` legt einen neuen Ordner `liv_pipeline` an. Für ein öffentliches
Repository ist keine GitHub-Anmeldung zum Herunterladen nötig.

### 3. FASTQ-Dateien ablegen

Die 48 gelieferten Dateien im Finder oder per Kopieren direkt in
`liv_pipeline/data/raw/` legen. Es dürfen keine Unterordner dazwischen liegen.
Dateinamen nicht verändern und keine `metadata/samples.tsv` selbst erstellen.
Zur Kontrolle kann im Projektordner ausgeführt werden:

```bash
find data/raw -name '*.fastq.gz' | wc -l
```

Für den Kursdatensatz sollte die Ausgabe `48` sein. Der erste Pipeline-Schritt
liest daraus die Bedingungen, Zeitpunkte, Replikate und R1/R2-Zuordnung und
schreibt die lokale, nicht versionierte Sample-Tabelle.

### 4. Umgebung einrichten und Pipeline starten

Jetzt im Projektordner:

```bash
./setup.sh
conda activate LIV
./run_pipeline.R
```

`setup.sh` erstellt die Conda-Umgebung `LIV` und installiert R, HISAT2,
FastQC, fastp, samtools, featureCounts, MultiQC und die benötigten Bioconductor-
Pakete. Am Ende prüft ein kurzer Selbsttest zusätzlich Java/FastQC sowie die
wichtigsten R-Pakete. Danach muss die Umgebung in jedem neuen Terminal mit
`conda activate LIV` aktiviert werden. Wenn `conda` noch nicht bekannt ist,
beendet `setup.sh` sich mit einer deutschen Anleitung; typischerweise hilft
`conda init zsh` und das Öffnen eines neuen Terminalfensters. Falls Conda
noch gar nicht installiert ist, empfiehlt `setup.sh` Miniforge (unter
Apple-Silicon nativ für `arm64`).

`./run_pipeline.R` führt alle nummerierten R-Schritte in der richtigen
Reihenfolge aus und stoppt beim ersten Fehler. Die wichtigsten Ergebnisse
liegen danach hier:

- `results/qc/` und `results/multiqc/`: Qualitätsberichte;
- `results/counts/`: menschliche und virale Roh-Count-Matrizen;
- `results/deseq2/human/` und `results/deseq2/virus/`: DESeq2-Tabellen,
  signifikante Gene und DEG-Listen;
- `results/deseq2/*/plots/`: ggplot2-MA-Plots sowie Volcano-PDFs (vektorbasiert)
  und 300-dpi-PNGs.

Der erste Lauf lädt die Referenzen von NCBI und kann wegen GRCh38 mehrere
Gigabyte Speicherplatz und längere Zeit benötigen. Bei Problemen erscheint
eine kurze deutsche Fehlermeldung. Für eine Diagnose können in
`config/parameters.R` vorübergehend `verbose_commands = TRUE` und
`verbose_samples = TRUE` gesetzt werden; die empfohlenen Standardwerte
halten speicherintensive Schritte auf ungefähr 24 GB RAM.

Auf Apple Silicon sollte Miniforge nativ für arm64 verwendet werden. Falls ein
Bioconda-Paket auf der eigenen Plattform nicht verfügbar ist, muss einmalig eine
Rosetta/x86-conda-Umgebung eingerichtet werden; `setup.sh` bricht in diesem Fall
mit einer verständlichen Fehlermeldung ab, statt eine halbfertige Umgebung zu
hinterlassen.
Homebrew ist keine zusätzliche Pipeline-Abhängigkeit; es ist lediglich ein
optionaler Weg, Miniforge zu installieren. Die [offizielle Miniforge-Dokumentation](https://github.com/conda-forge/miniforge)
listet einen nativen macOS-arm64-Installer, und [Bioconda](https://bioconda.github.io/faqs.html)
unterstützt macOS-arm64.

Der erste Lauf benötigt Internetzugang und wegen GRCh38/HISAT2 mehrere GB
freien Speicher. Spätere Läufe verwenden bereits heruntergeladene Referenzen
und Indizes wieder. Die Analyseergebnisse erscheinen unter `results/`.

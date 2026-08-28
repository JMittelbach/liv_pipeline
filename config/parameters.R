# User-editable parameters for the teaching pipeline.
#
# Students normally do not need to edit this file for the supplied data.
# FASTQ metadata is generated locally from filenames by 00_prepare_metadata.R.
# All paths below are relative to this project directory.

config <- list(
    raw_dir = file.path(PROJECT_DIR, "data", "raw"),
    samples_tsv = file.path(PROJECT_DIR, "metadata", "samples.tsv"),
    reference_dir = file.path(PROJECT_DIR, "data", "reference"),
    results_dir = file.path(PROJECT_DIR, "results"),

    # AC_000008.1 is the Human adenovirus 5 reference sequence.
    virus_accession = "AC_000008.1",
    # Change the following human source fields together for another host assembly.
    human_assembly = "GCF_000001405.40",
    human_reference_label = "GRCh38.p14",
    human_ftp_base = paste0(
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/",
        "GCF_000001405.40_GRCh38.p14/"
    ),
    human_fasta_source = "GCF_000001405.40_GRCh38.p14_genomic.fna.gz",
    human_gtf_source = "GCF_000001405.40_GRCh38.p14_genomic.gtf.gz",

    # Resource and preprocessing defaults for the supplied teaching data.
    threads = 8L,
    ram_budget_gb = 24L,
    # One sort buffer per thread keeps the peak samtools memory near 8 GB here.
    samtools_sort_memory = "1G",
    hisat2_build_threads = 6L,
    hisat2_memory_map = TRUE,
    verbose_commands = FALSE,
    verbose_samples = FALSE,
    fastp_quality = 20L,
    fastp_min_length = 30L,

    # featureCounts: 0 = unstranded, 1 = forward, 2 = reverse.
    strandedness = 0L,

    condition_levels = c("mock_infected", "WT", "UBM2", "UBM5"),
    # The supplied filenames contain two timepoints. Add a third value here
    # only when the corresponding FASTQ pairs really exist in data/raw.
    timepoint_levels = c("08hpi", "24hpi"),
    expected_replicates = 3L,

    # DESeq2 direct model:
    #   ~ deseq_covariates + group
    # where group is the condition-by-timepoint combination. This tests, for
    # example, UBM2 versus WT specifically at 08hpi without mixing timepoints.
    # Leave empty unless a real blocking variable is known. The currently
    # available "replicate" column may be used only if replicate 1/2/3 denotes
    # matched experimental blocks across groups, not merely independent repeats.
    deseq_covariates = character(),
    # Global time-course LRT, if TRUE:
    #   full    ~ deseq_covariates + condition * timepoint
    #   reduced ~ deseq_covariates + condition + timepoint
    run_interaction_lrt = TRUE,

    # Mock samples remain in both raw matrices but are excluded from viral DE.
    virus_analysis_conditions = c("WT", "UBM2", "UBM5"),
    # Each entry defines numerator versus denominator at selected timepoints.
    # To test only one timepoint, use for example timepoints = "08hpi".
    virus_contrasts = list(
        list(
            numerator = "UBM2",
            denominator = "WT",
            timepoints = c("08hpi", "24hpi")
        ),
        list(
            numerator = "UBM5",
            denominator = "WT",
            timepoints = c("08hpi", "24hpi")
        )
    ),
    # Host DE uses all four conditions, with mock as its reference condition.
    human_analysis_conditions = c("mock_infected", "WT", "UBM2", "UBM5"),
    human_contrasts = list(
        list(
            numerator = "WT",
            denominator = "mock_infected",
            timepoints = c("08hpi", "24hpi")
        ),
        list(
            numerator = "UBM2",
            denominator = "mock_infected",
            timepoints = c("08hpi", "24hpi")
        ),
        list(
            numerator = "UBM5",
            denominator = "mock_infected",
            timepoints = c("08hpi", "24hpi")
        ),
        list(
            numerator = "UBM2",
            denominator = "WT",
            timepoints = c("08hpi", "24hpi")
        ),
        list(
            numerator = "UBM5",
            denominator = "WT",
            timepoints = c("08hpi", "24hpi")
        )
    ),

    # Count filtering, statistical significance, and plot/DEG cut-offs.
    min_count = 10L,
    min_samples = 3L,
    alpha = 0.05,
    deg_abs_log2fc = 1.0,
    volcano_top_labels = 10L,
    # Ratio is standard for host counts; poscounts is safer for sparse viral counts.
    human_size_factor_type = "ratio",
    virus_size_factor_type = "poscounts"
)

# Derived paths are kept here so every script receives one consistent config.
config$virus_dir <- file.path(config$reference_dir, "virus")
config$virus_fasta <- file.path(
    config$virus_dir,
    paste0(config$virus_accession, ".fa")
)
config$virus_gff <- file.path(
    config$virus_dir,
    paste0(config$virus_accession, ".gff3")
)
config$virus_saf <- file.path(
    config$virus_dir,
    paste0(config$virus_accession, ".saf")
)
config$virus_gene_map <- file.path(
    config$virus_dir,
    paste0(config$virus_accession, "_gene_names.tsv")
)
config$virus_index_prefix <- file.path(
    config$virus_dir,
    "hisat2_index",
    config$virus_accession
)

config$human_dir <- file.path(config$reference_dir, "human")
config$human_fasta <- file.path(
    config$human_dir,
    paste0(config$human_reference_label, ".fa")
)
config$human_gtf <- file.path(
    config$human_dir,
    paste0(config$human_reference_label, ".gtf")
)
config$human_splice_sites <- file.path(
    config$human_dir,
    paste0(config$human_reference_label, "_splice_sites.txt")
)
config$human_index_prefix <- file.path(
    config$human_dir,
    "hisat2_index",
    config$human_reference_label
)

config$trimmed_dir <- file.path(config$results_dir, "trimmed_fastq")
config$nonhuman_dir <- file.path(config$results_dir, "nonhuman_fastq")
config$human_filter_dir <- file.path(config$results_dir, "human_filter")
config$human_alignment_dir <- file.path(config$results_dir, "human_alignment")
config$alignment_dir <- file.path(config$results_dir, "virus_alignment")
config$counts_dir <- file.path(config$results_dir, "counts")
config$deseq2_dir <- file.path(config$results_dir, "deseq2")

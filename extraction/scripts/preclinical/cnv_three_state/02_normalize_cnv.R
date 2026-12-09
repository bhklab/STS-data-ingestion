library(data.table)

OUTPUT_DIR <- "extraction/data/proc/preclinical/CCLE/cnv_three_state"

# Select normalization statistic
BASELINE <- "median_cn"

# Load extracted CNV and baseline statistics
input <- readRDS(
    file.path(OUTPUT_DIR, "cnv_baseline_input.rds")
)

cnv_assay <- input$cnv_assay
baselines <- copy(input$baselines)

# Align baselines with CNV matrix columns
baselines <- baselines[
    match(colnames(cnv_assay), sample_id)
]

stopifnot(
    identical(baselines$sample_id, colnames(cnv_assay)),
    BASELINE %in% names(baselines)
)

baseline_values <- baselines[[BASELINE]]

stopifnot(
    all(is.finite(baseline_values)),
    all(baseline_values > 0)
)

# Normalize each gene by its cell-line baseline
cnv_normalized <- sweep(
    cnv_assay,
    MARGIN = 2,
    STATS = baseline_values,
    FUN = "/"
)

# Confirm missing values are preserved
stopifnot(
    identical(is.na(cnv_assay), is.na(cnv_normalized))
)

# Summarize normalized measurements
normalization_summary <- rbindlist(
    lapply(colnames(cnv_normalized), function(sample) {

        x <- cnv_normalized[, sample]

        data.table(
            sample_id = sample,
            min_cn = min(x, na.rm = TRUE),
            max_cn = max(x, na.rm = TRUE),
            mean_cn = mean(x, na.rm = TRUE),
            median_cn = median(x, na.rm = TRUE),
            sd_cn = sd(x, na.rm = TRUE)
        )
    })
)

baselines[, selected_baseline := baseline_values]

# Save normalized data
saveRDS(
    list(
        cnv_original = cnv_assay,
        cnv_normalized = cnv_normalized,
        gene_metadata = input$gene_metadata,
        baselines = baselines,
        baseline_method = BASELINE
    ),
    file.path(OUTPUT_DIR, "cnv_normalized.rds")
)

fwrite(
    normalization_summary,
    file.path(OUTPUT_DIR, "normalization_summary.csv")
)

# Print results
cat("\nBaseline method:", BASELINE, "\n")

cat("\nSelected baselines:\n")
print(baselines[, .(
    sample_id,
    selected_baseline
)])

cat("\nNormalized CNV summary:\n")
print(normalization_summary)

cat("\nOverall normalized CNV distribution:\n")
print(summary(as.vector(cnv_normalized)))
library(data.table)

OUTPUT_DIR <- "extraction/data/proc/preclinical/CCLE/cnv_three_state"

# 1. Load CNV measurements --------------------------------

input <- readRDS(
    file.path(OUTPUT_DIR, "cnv_normalized.rds")
)

cnv_original <- input$cnv_original
cnv_normalized <- input$cnv_normalized

stopifnot(
    identical(dimnames(cnv_original), dimnames(cnv_normalized)),
    identical(is.na(cnv_original), is.na(cnv_normalized))
)


# 2. Define candidate thresholds -------------------------

DELETION_STRICT <- 0.3
DELETION_RELAXED <- 0.5
AMPLIFICATION <- 2


# 3. Define classification function ----------------------

classify_cnv <- function(mat, deletion, amplification) {

    stopifnot(deletion < amplification)

    values <- as.vector(mat)

    status <- fcase(
        !is.finite(values), NA_integer_,
        values <= deletion, -1L,
        values >= amplification, 1L,
        default = 0L
    )

    matrix(
        status,
        nrow = nrow(mat),
        ncol = ncol(mat),
        dimnames = dimnames(mat)
    )
}


# 4. Classify normalized measurements --------------------

normalized_03 <- classify_cnv(
    cnv_normalized,
    DELETION_STRICT,
    AMPLIFICATION
)

normalized_05 <- classify_cnv(
    cnv_normalized,
    DELETION_RELAXED,
    AMPLIFICATION
)


# 5. Classify original measurements for comparison -------

original_03 <- classify_cnv(
    cnv_original,
    DELETION_STRICT,
    AMPLIFICATION
)

original_05 <- classify_cnv(
    cnv_original,
    DELETION_RELAXED,
    AMPLIFICATION
)

classifications <- list(
    normalized_03 = normalized_03,
    normalized_05 = normalized_05,
    original_03 = original_03,
    original_05 = original_05
)

# Confirm missing measurements are preserved
for (mat in classifications) {
    stopifnot(
        identical(is.na(mat), is.na(cnv_original))
    )
}


# 6. Calculate classification counts ---------------------

count_status <- function(mat) {
    as.integer(
        table(factor(mat, levels = -1:1))
    )
}

summary_table <- data.table(
    status = -1:1,
    classification = c(
        "Deletion",
        "Neutral",
        "Amplification"
    ),
    normalized_03 = count_status(normalized_03),
    normalized_05 = count_status(normalized_05),
    original_03 = count_status(original_03),
    original_05 = count_status(original_05)
)


# 7. Calculate effective sample-specific thresholds -------

thresholds <- copy(input$baselines)

thresholds[, `:=`(
    deletion_03 = selected_baseline * DELETION_STRICT,
    deletion_05 = selected_baseline * DELETION_RELAXED,
    amplification = selected_baseline * AMPLIFICATION
)]


# 8. Save outputs ----------------------------------------

saveRDS(
    list(
        cnv_original = cnv_original,
        cnv_normalized = cnv_normalized,
        classifications = classifications,
        gene_metadata = input$gene_metadata,
        baselines = input$baselines,
        thresholds = thresholds,
        baseline_method = input$baseline_method
    ),
    file.path(OUTPUT_DIR, "cnv_classifications.rds")
)

fwrite(
    summary_table,
    file.path(OUTPUT_DIR, "classification_summary.csv")
)

fwrite(
    thresholds[, .(
        sample_id,
        selected_baseline,
        deletion_03,
        deletion_05,
        amplification
    )],
    file.path(OUTPUT_DIR, "sample_thresholds.csv")
)


# 9. Print results ---------------------------------------

cat("\nClassification summary:\n")
print(summary_table)

cat("\nNormalized 0.3 vs normalized 0.5:\n")
print(table(normalized_03, normalized_05))

cat("\nOriginal vs normalized (deletion = 0.3):\n")
print(table(original_03, normalized_03))

cat("\nOriginal vs normalized (deletion = 0.5):\n")
print(table(original_05, normalized_05))

cat("\nMissing measurements:",
    sum(is.na(cnv_original)), "\n")
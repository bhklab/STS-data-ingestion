library(data.table)
library(ggplot2)

OUTPUT_DIR <- "extraction/data/proc/preclinical/CCLE/cnv_three_state"
PLOT_DIR <- file.path(OUTPUT_DIR, "plots")

dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)


# 1. Load classification results -------------------------

input <- readRDS(
    file.path(OUTPUT_DIR, "cnv_classifications.rds")
)

classifications <- input$classifications


# 2. Calculate alteration fractions ----------------------

fractions <- rbindlist(
    lapply(names(classifications), function(method_name) {

        mat <- classifications[[method_name]]

        rbindlist(
            lapply(colnames(mat), function(sample) {

                x <- mat[, sample]

                n_valid <- sum(!is.na(x))

                stopifnot(n_valid > 0)

                n_deletion <- sum(x == -1, na.rm = TRUE)
                n_neutral <- sum(x == 0, na.rm = TRUE)
                n_amplification <- sum(x == 1, na.rm = TRUE)

                data.table(
                    sample_id = sample,
                    method = method_name,

                    n_genes = length(x),
                    n_valid = n_valid,
                    n_missing = sum(is.na(x)),

                    n_deletion = n_deletion,
                    n_neutral = n_neutral,
                    n_amplification = n_amplification,

                    deletion_fraction =
                        n_deletion / n_valid,

                    neutral_fraction =
                        n_neutral / n_valid,

                    amplification_fraction =
                        n_amplification / n_valid,

                    altered_fraction =
                        (n_deletion + n_amplification) / n_valid
                )
            })
        )
    })
)

stopifnot(all(
    abs(
        fractions$deletion_fraction +
        fractions$neutral_fraction +
        fractions$amplification_fraction - 1
    ) < 1e-10
))

# Add percentage columns
fractions[, `:=`(
    deletion_pct = deletion_fraction * 100,
    neutral_pct = neutral_fraction * 100,
    amplification_pct = amplification_fraction * 100,
    altered_pct = altered_fraction * 100
)]

fwrite(
    fractions,
    file.path(OUTPUT_DIR, "sample_alteration_fractions.csv")
)


# 3. Prepare plotting data -------------------------------

short_name <- function(x) {
    sub("_(SOFT_TISSUE|ENDOMETRIUM)$", "", x)
}

fractions[, sample := short_name(sample_id)]

# Rank cell lines by alteration burden
sample_order <- fractions[
    method == "normalized_05"
][order(-altered_fraction), sample]

fractions[, sample := factor(
    sample,
    levels = rev(sample_order)
)]

fractions[, method := factor(
    method,
    levels = c(
        "normalized_03",
        "normalized_05",
        "original_03",
        "original_05"
    ),
    labels = c(
        "Normalized (0.3)",
        "Normalized (0.5)",
        "Original (0.3)",
        "Original (0.5)"
    )
)]

plot_data <- melt(
    fractions,
    id.vars = c("sample_id", "sample", "method"),
    measure.vars = c(
        "deletion_fraction",
        "neutral_fraction",
        "amplification_fraction"
    ),
    variable.name = "classification",
    value.name = "fraction"
)

plot_data[, classification := factor(
    classification,
    levels = c(
        "deletion_fraction",
        "neutral_fraction",
        "amplification_fraction"
    ),
    labels = c(
        "Deletion",
        "Neutral",
        "Amplification"
    )
)]

cnv_colors <- c(
    "Deletion" = "#2563EB",
    "Neutral" = "#B0B0B0",
    "Amplification" = "#B91C1C"
)

theme_set(
    theme_bw(base_size = 12) +
    theme(
        plot.title = element_text(face = "bold"),
        legend.position = "bottom",
        panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold")
    )
)

save_plot <- function(plot, filename,
                      width = 14, height = 9) {

    ggsave(
        file.path(PLOT_DIR, filename),
        plot = plot,
        width = width,
        height = height,
        dpi = 300,
        bg = "white"
    )
}


# 4. Plot 1: Complete classification distributions -------

p1 <- ggplot(
    plot_data,
    aes(
        x = sample,
        y = fraction,
        fill = classification
    )
) +
    geom_col() +
    facet_wrap(~ method, ncol = 2) +
    coord_flip() +
    scale_fill_manual(values = cnv_colors) +
    scale_y_continuous(
        labels = scales::label_percent()
    ) +
    labs(
        title = "CNV classification distribution per cell line",
        x = "Cell line",
        y = "Percentage of measured genes",
        fill = "Classification"
    )

save_plot(
    p1,
    "04_classification_distributions.png"
)


# 5. Plot 2: Deletion and amplification fractions ---------

p2 <- ggplot(
    plot_data[classification != "Neutral"],
    aes(
        x = sample,
        y = fraction,
        fill = classification
    )
) +
    geom_col() +
    facet_wrap(~ method, ncol = 2) +
    coord_flip() +
    scale_fill_manual(values = cnv_colors) +
    scale_y_continuous(
        labels = scales::label_percent()
    ) +
    labs(
        title = "Copy-number alteration burden per cell line",
        subtitle = "Deletion and amplification fractions",
        x = "Cell line",
        y = "Percentage of measured genes",
        fill = "Classification"
    )

save_plot(
    p2,
    "05_alteration_fractions.png"
)


# 6. Plot 3: Compare total alteration burden --------------

p3 <- ggplot(
    fractions,
    aes(
        x = sample,
        y = altered_fraction,
        fill = method
    )
) +
    geom_col(position = "dodge") +
    coord_flip() +
    scale_y_continuous(
        labels = scales::label_percent()
    ) +
    labs(
        title = "Total alteration fraction by cell line",
        subtitle = "Comparison of thresholds and normalization",
        x = "Cell line",
        y = "Percentage of altered genes",
        fill = "Method"
    )

save_plot(
    p3,
    "06_alteration_burden_comparison.png"
)


# 7. Plot 4: Distribution across cell lines ---------------

p4 <- ggplot(
    fractions,
    aes(
        x = altered_fraction,
        fill = method
    )
) +
    geom_histogram(
        bins = 10,
        color = "white"
    ) +
    geom_rug() +
    facet_wrap(~ method, ncol = 2) +
    scale_x_continuous(
        labels = scales::label_percent()
    ) +
    labs(
        title = "Distribution of alteration burden",
        x = "Fraction of altered genes",
        y = "Number of cell lines"
    ) +
    theme(legend.position = "none")

save_plot(
    p4,
    "07_alteration_burden_distribution.png"
)


# 8. Plot 5: Deletion versus amplification burden ----------

p5 <- ggplot(
    fractions,
    aes(
        x = deletion_fraction,
        y = amplification_fraction
    )
) +
    geom_point(size = 3, color = "#2563EB") +
    geom_text(
        aes(label = sample),
        vjust = -0.8,
        size = 3,
        check_overlap = TRUE
    ) +
    facet_wrap(~ method, ncol = 2) +
    scale_x_continuous(
        labels = scales::label_percent(),
        expand = expansion(mult = c(0.05, 0.15))
    ) +
    scale_y_continuous(
        labels = scales::label_percent(),
        expand = expansion(mult = c(0.05, 0.15))
    ) +
    labs(
        title = "Deletion versus amplification burden",
        x = "Percentage of deleted genes",
        y = "Percentage of amplified genes"
    )

save_plot(
    p5,
    "08_deletion_vs_amplification.png"
)


# 9. Print results ---------------------------------------

cat("\nMedian-normalized results (deletion = 0.3):\n")

print(
    fractions[method == "Normalized (0.3)", .(
        sample_id,
        n_deletion,
        n_neutral,
        n_amplification,
        deletion_pct,
        amplification_pct,
        altered_pct
    )][order(-altered_pct)]
)

cat("\nMedian-normalized results (deletion = 0.5):\n")

print(
    fractions[method == "Normalized (0.5)", .(
        sample_id,
        n_deletion,
        n_neutral,
        n_amplification,
        deletion_pct,
        amplification_pct,
        altered_pct
    )][order(-altered_pct)]
)

cat("\nAlteration burden across cell lines:\n")

print(
    fractions[, .(
        min_altered_pct = min(altered_pct),
        mean_altered_pct = mean(altered_pct),
        median_altered_pct = median(altered_pct),
        max_altered_pct = max(altered_pct)
    ), by = method]
)

cat("\nOutputs saved to:", OUTPUT_DIR, "\n")
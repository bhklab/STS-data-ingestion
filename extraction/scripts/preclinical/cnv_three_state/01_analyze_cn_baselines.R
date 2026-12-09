library(PharmacoGx)
library(SummarizedExperiment)
library(data.table)
library(ggplot2)

# Configuration -------------------------------------------

PSET_FILE <- "extraction/data/raw/preclinical/CCLE_2019.RDS"
CELL_LINE_FILE <- "extraction/data/proc/preclinical/CCLE/pre_clinical_sample.csv"

OUTPUT_DIR <- "extraction/data/proc/preclinical/CCLE/cnv_three_state"
PLOT_DIR <- file.path(OUTPUT_DIR, "plots")

dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)


# 1. Load CCLE PharmacoSet --------------------------------

ccle <- readRDS(PSET_FILE)

cnv_se <- ccle@molecularProfiles[["cnv.gene_log2"]]

cnv_assay <- as.matrix(assay(cnv_se))

gene_metadata <- as.data.frame(rowData(cnv_se))


# 2. Extract STS cell lines ------------------------------

cell_lines <- fread(CELL_LINE_FILE)

samples <- unique(sub("^CCLE_", "", cell_lines$id))

available_samples <- intersect(
    samples,
    colnames(cnv_assay)
)

missing_samples <- setdiff(
    samples,
    colnames(cnv_assay)
)

cnv_assay <- cnv_assay[
    , available_samples, drop = FALSE
]

stopifnot(
    ncol(cnv_assay) > 0,
    all(is.na(cnv_assay) |
        (is.finite(cnv_assay) & cnv_assay > 0))
)

cat("Genes:", nrow(cnv_assay), "\n")
cat("Available samples:", ncol(cnv_assay), "\n")
cat("Missing samples:", length(missing_samples), "\n")

print(missing_samples)


# 3. Estimate mode using kernel density ------------------

estimate_mode <- function(x) {

    x <- x[is.finite(x)]

    if (length(x) == 0L) {
        return(NA_real_)
    }

    if (length(unique(x)) == 1L) {
        return(x[1])
    }

    d <- density(
        x,
        from = 0,
        to = max(x),
        n = 16384
    )

    d$x[which.max(d$y)]
}


# 4. Calculate baseline statistics -----------------------

baselines <- rbindlist(
    lapply(colnames(cnv_assay), function(sample) {

        x <- cnv_assay[, sample]
        valid <- x[is.finite(x)]

        stopifnot(length(valid) > 0)

        data.table(
            sample_id = sample,
            n_genes = length(x),
            n_valid = length(valid),
            n_missing = sum(is.na(x)),
            min_cn = min(valid),
            max_cn = max(valid),
            sd_cn = sd(valid),
            mean_cn = mean(valid),
            median_cn = median(valid),
            mode_cn = estimate_mode(valid)
        )
    })
)

print(baselines)

fwrite(
    baselines,
    file.path(OUTPUT_DIR, "sample_cn_baselines.csv")
)


# 5. Convert CNV matrix to long format -------------------

cnv_long <- data.table(
    sample_id = rep(
        colnames(cnv_assay),
        each = nrow(cnv_assay)
    ),
    gene = rep(
        rownames(cnv_assay),
        times = ncol(cnv_assay)
    ),
    relative_cn = as.vector(cnv_assay)
)

cnv_long <- cnv_long[is.finite(relative_cn)]

# Shorten sample names for plotting
short_name <- function(x) {
    sub("_(SOFT_TISSUE|ENDOMETRIUM)$", "", x)
}

cnv_long[, sample := short_name(sample_id)]


# 6. Prepare baseline statistics for plotting ------------

baseline_long <- melt(
    baselines,
    id.vars = "sample_id",
    measure.vars = c(
        "mean_cn",
        "median_cn",
        "mode_cn"
    ),
    variable.name = "statistic",
    value.name = "baseline"
)

baseline_long[, statistic := factor(
    statistic,
    levels = c("mean_cn", "median_cn", "mode_cn"),
    labels = c("Mean", "Median", "Mode")
)]

baseline_long[, sample := short_name(sample_id)]

stat_colors <- c(
    "Mean"   = "#DC2626",
    "Median" = "#059669",
    "Mode"   = "#2563EB"
)

theme_set(
    theme_bw(base_size = 12) +
    theme(
        plot.title = element_text(face = "bold"),
        legend.position = "bottom",
        strip.text = element_text(face = "bold"),
        panel.grid.minor = element_blank()
    )
)

# Zoom into the main distribution without removing data
x_max <- max(
    quantile(cnv_long$relative_cn, 0.99),
    baseline_long$baseline
) * 1.05


# 7. Plot 1: Individual cell-line CNV distributions -------

p1 <- ggplot(
    cnv_long,
    aes(x = relative_cn)
) +
    geom_histogram(
        binwidth = 0.025,
        fill = "grey75",
        color = "white"
    ) +
    geom_vline(
        data = baseline_long,
        aes(
            xintercept = baseline,
            color = statistic
        ),
        linewidth = 0.9,
        linetype = "dashed"
    ) +
    facet_wrap(
        ~ sample,
        ncol = 4,
        scales = "free_y"
    ) +
    scale_color_manual(values = stat_colors) +
    coord_cartesian(xlim = c(0, x_max)) +
    labs(
        title = "Relative copy-number distributions by cell line",
        subtitle = "Comparison of mean, median and estimated mode",
        x = "Linear relative copy number",
        y = "Number of genes",
        color = "Baseline statistic"
    )

ggsave(
    file.path(PLOT_DIR, "01_sample_cn_distributions.png"),
    plot = p1,
    width = 16,
    height = 12,
    dpi = 300,
    bg = "white"
)


# 8. Plot 2: Distribution of baseline statistics ----------

p2 <- ggplot(
    baseline_long,
    aes(x = baseline, fill = statistic)
) +
    geom_histogram(
        bins = 10,
        color = "white"
    ) +
    geom_rug(
        aes(color = statistic),
        show.legend = FALSE
    ) +
    facet_wrap(
        ~ statistic,
        nrow = 1
    ) +
    scale_fill_manual(values = stat_colors) +
    scale_color_manual(values = stat_colors) +
    labs(
        title = "Distribution of CN baselines across cell lines",
        x = "Linear relative copy number",
        y = "Number of cell lines"
    ) +
    theme(legend.position = "none")

ggsave(
    file.path(PLOT_DIR, "02_baseline_distributions.png"),
    plot = p2,
    width = 13,
    height = 5,
    dpi = 300,
    bg = "white"
)


# 9. Plot 3: Compare baselines per cell line ---------------

p3 <- ggplot(
    baseline_long,
    aes(
        x = sample,
        y = baseline,
        color = statistic,
        shape = statistic
    )
) +
    geom_hline(
        yintercept = 1,
        linetype = "dotted",
        color = "grey40"
    ) +
    geom_point(
        size = 3,
        position = position_dodge(width = 0.5)
    ) +
    scale_color_manual(values = stat_colors) +
    coord_flip() +
    labs(
        title = "Comparison of baseline statistics per cell line",
        subtitle = "Dotted line represents relative CN = 1",
        x = "Cell line",
        y = "Linear relative copy number",
        color = "Statistic",
        shape = "Statistic"
    )

ggsave(
    file.path(PLOT_DIR, "03_sample_baseline_comparison.png"),
    plot = p3,
    width = 11,
    height = 8,
    dpi = 300,
    bg = "white"
)


# 10. Save data for subsequent normalization -------------

saveRDS(
    list(
        cnv_assay = cnv_assay,
        gene_metadata = gene_metadata,
        baselines = baselines,
        cnv_scale = "linear_relative_cn"
    ),
    file.path(OUTPUT_DIR, "cnv_baseline_input.rds")
)


# 11. Print summary --------------------------------------

cat("\nBaseline statistics across cell lines:\n")

print(
    baselines[, .(
        sample_id,
        mean_cn,
        median_cn,
        mode_cn
    )]
)

cat("\nMean distribution:\n")
print(summary(baselines$mean_cn))

cat("\nMedian distribution:\n")
print(summary(baselines$median_cn))

cat("\nMode distribution:\n")
print(summary(baselines$mode_cn))

cat("\nOutputs saved to:", OUTPUT_DIR, "\n")
# Plotting only: restore the original ggplot2 presentation of Figures 1 and 2.
# Inputs are the completed corrected TSV exports; no analysis is refitted.
# Source styles: 05_Fig1_metagene_by_expression.ipynb and
# 06_Fig2_methylation_states_expression.ipynb, final plotting cells.

fig12_read_tsv <- function(path) {
  if (!file.exists(path)) stop("Missing plotting input: ", path)
  con <- if (grepl("\\.gz$", path)) gzfile(path, open = "rt") else file(path, open = "rt")
  on.exit(close(con))
  read.delim(con, header = TRUE, sep = "\t", quote = "", comment.char = "",
             na.strings = c("NA", "", "NaN"), stringsAsFactors = FALSE,
             check.names = FALSE)
}

fig12_require_columns <- function(d, columns, label) {
  missing <- setdiff(columns, names(d))
  if (length(missing)) stop(label, " lacks columns: ", paste(missing, collapse = ", "))
}

fig12_write_tsv <- function(d, path) {
  # Preserve round-trip decimal precision in the numerical QA exports.
  out <- d
  for (name in names(out)) {
    if (is.double(out[[name]])) {
      finite <- is.finite(out[[name]])
      z <- rep(NA_character_, length(out[[name]]))
      z[finite] <- format(out[[name]][finite], digits = 17, scientific = TRUE, trim = TRUE)
      out[[name]] <- z
    }
  }
  write.table(out, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

fig12_check_profile <- function(d, counts, label) {
  fig12_require_columns(d, c("group", "bin_global", "bin_index", "region",
                            "mean_meth", "sem", "sd_meth", "n_total",
                            "n_unique_genes", "n_finite", "n_ordinary_NA", "n_NaN"), label)
  stopifnot(nrow(d) == 140L * length(counts),
            setequal(d$group, names(counts)),
            !anyDuplicated(paste(d$group, d$bin_global)),
            all(is.finite(d$mean_meth)), all(is.finite(d$sem)),
            all(d$sem >= 0), all(d$n_finite > 1L),
            all(d$n_total == d$n_finite + d$n_ordinary_NA + d$n_NaN),
            max(abs(d$sem - d$sd_meth / sqrt(d$n_finite))) < 1e-14)
  for (group in names(counts)) {
    g <- d[d$group == group, , drop = FALSE]
    stopifnot(identical(sort(as.integer(g$bin_global)), seq_len(140L)),
              all(g$n_total == counts[[group]]),
              all(g$n_unique_genes == counts[[group]]))
  }
  expected_region <- ifelse(d$bin_global <= 20L, "upstream",
                            ifelse(d$bin_global <= 120L, "body", "downstream"))
  expected_index <- d$bin_global - ifelse(expected_region == "upstream", 0L,
                                          ifelse(expected_region == "body", 20L, 120L))
  stopifnot(identical(as.character(d$region), expected_region),
            all(d$bin_index == expected_index))
  invisible(TRUE)
}

fig12_save <- function(plot, stem, out_dir, width, height) {
  paths <- file.path(out_dir, paste0(stem, c(".pdf", ".png")))
  if (any(file.exists(paths))) stop("Refusing to overwrite figure output: ", stem)
  ggplot2::ggsave(paths[[1]], plot = plot, device = grDevices::cairo_pdf,
                 width = width, height = height, units = "in", bg = "white",
                 family = "sans", fallback_resolution = 600)
  ggplot2::ggsave(paths[[2]], plot = plot, device = grDevices::png, type = "cairo-png",
                 width = width, height = height, units = "in", dpi = 180, bg = "white")
  invisible(paths)
}

render_figures_1_2 <- function(data_root, out_dir) {
  for (pkg in c("ggplot2", "patchwork", "scales")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Required plotting package is missing: ", pkg)
  }
  if (utils::packageVersion("ggplot2") < numeric_version("3.4.0")) {
    stop("ggplot2 >= 3.4.0 is required for the original linewidth-based plotting code.")
  }
  if (!capabilities("cairo")) stop("R needs Cairo graphics support for these exports.")
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(out_dir)) stop("Cannot create figure output directory: ", out_dir)
  data_root <- normalizePath(data_root, mustWork = TRUE)
  out_dir <- normalizePath(out_dir, mustWork = TRUE)
  input_root <- file.path(data_root, "figures_1_2")
  read_source <- function(name) fig12_read_tsv(file.path(input_root, "source_data", name))
  read_display <- function(name) fig12_read_tsv(file.path(input_root, "figure_data", name))

  expression_levels <- c("Low", "Intermediate", "High")
  expression_counts <- c(Low = 15047L, Intermediate = 7221L, High = 3884L)
  expression_colors <- c(Low = "firebrick", Intermediate = "forestgreen", High = "steelblue")
  # The factor order reproduces the original low/low-bottom, high/high-top layout.
  state_levels <- c("Low Prom, Low Body", "Low Prom, High Body",
                    "High Prom, Low Body", "High Prom, High Body")
  state_labels <- c("Low Promoter\nLow Gene Body", "Low Promoter\nHigh Gene Body",
                    "High Promoter\nLow Gene Body", "High Promoter\nHigh Gene Body")
  state_counts <- setNames(c(11743L, 8038L, 82L, 586L), state_levels)
  state_colors <- setNames(c("#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3"), state_levels)

  f1 <- read_source("Figure1_MC09_summed_TPM_final.tsv")
  f2 <- read_source("Figure2C_MC24_MC24_states_final.tsv")
  fig12_check_profile(f1, expression_counts, "Figure 1")
  fig12_check_profile(f2, state_counts, "Figure 2C")
  f1$group <- factor(f1$group, levels = expression_levels)
  f2$group <- factor(f2$group, levels = state_levels)
  f1 <- f1[order(f1$group, f1$bin_global), , drop = FALSE]
  f2 <- f2[order(f2$group, f2$bin_global), , drop = FALSE]
  # Keep the corrected bin-center geometry. Figure 2 gives each region equal width.
  f2$plot_x <- ifelse(f2$region == "upstream", -2 + 2 * (f2$bin_index - 0.5) / 20,
                      ifelse(f2$region == "body", 2 * (f2$bin_index - 0.5) / 100,
                             2 + 2 * (f2$bin_index - 0.5) / 20))
  stopifnot(all(vapply(split(f2$plot_x, f2$group), function(x) !anyDuplicated(x), logical(1))))
  zoom <- f1[f1$bin_global %in% 17:21, , drop = FALSE]
  zoom$plot_x <- zoom$bin_global - 16.5
  stopifnot(nrow(zoom) == 15L)

  original_profile_theme <- ggplot2::theme_minimal(base_size = 14, base_family = "sans") +
    ggplot2::theme(plot.title = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   axis.line = ggplot2::element_line(color = "black"),
                   axis.ticks = ggplot2::element_line(color = "black"),
                   plot.tag = ggplot2::element_text(face = "bold", size = 16))

  p1a <- ggplot2::ggplot(f1, ggplot2::aes(x = bin_global, y = mean_meth, color = group)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = mean_meth - sem, ymax = mean_meth + sem,
                                     fill = group), alpha = 0.2, color = NA, show.legend = FALSE) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::geom_vline(xintercept = c(0.5, 140.5), linetype = "dashed", linewidth = 0.4,
                        color = "grey30") +
    ggplot2::geom_vline(xintercept = c(20.5, 120.5), linewidth = 0.5, color = "black") +
    ggplot2::scale_x_continuous(breaks = c(0.5, 20.5, 120.5, 140.5),
                               labels = c("-2000 bp", "TSS", "TTS", "+2000 bp")) +
    ggplot2::scale_color_manual(name = "Expression", values = expression_colors) +
    ggplot2::scale_fill_manual(name = "Expression", values = expression_colors) +
    ggplot2::labs(x = "Position relative to gene\n(flanks binned; gene body scaled)", y = "Mean mCG/CG") +
    original_profile_theme + ggplot2::guides(color = "none", fill = "none")

  p1b <- ggplot2::ggplot(zoom, ggplot2::aes(x = plot_x, y = mean_meth, color = group)) +
    ggplot2::annotate("rect", xmin = 4, xmax = 5, ymin = -Inf, ymax = Inf,
                      fill = "grey95", color = NA) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = mean_meth - sem, ymax = mean_meth + sem,
                                     fill = group), alpha = 0.2, color = NA, show.legend = FALSE) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::geom_vline(xintercept = 2.5, linetype = "dashed", linewidth = 0.5, color = "grey30") +
    ggplot2::geom_vline(xintercept = 4, linewidth = 0.6, color = "black") +
    ggplot2::scale_x_continuous(breaks = 0:5, labels = c("-400", "-300", "-200", "-100", "TSS", "1%")) +
    ggplot2::scale_y_continuous(breaks = c(0.02, 0.04, 0.06)) +
    ggplot2::coord_cartesian(xlim = c(0, 5), ylim = c(0.010, 0.077), expand = FALSE) +
    ggplot2::scale_color_manual(name = "Expression", values = expression_colors) +
    ggplot2::scale_fill_manual(name = "Expression", values = expression_colors) +
    ggplot2::labs(x = "Position relative to TSS\n(upstream in bp; gene body in %)", y = NULL) +
    original_profile_theme + ggplot2::theme(legend.position = "right")
  stopifnot(all(zoom$mean_meth - zoom$sem > 0.010),
            all(zoom$mean_meth + zoom$sem < 0.077))
  figure1 <- patchwork::wrap_plots(p1a, p1b, nrow = 1, widths = c(1, 1)) +
    patchwork::plot_annotation(tag_levels = "A", tag_prefix = "", tag_suffix = "",
                              theme = ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold", size = 16)))

  genes <- read_display("Figure2B_plotted_gene_values.tsv.gz")
  expression_stats <- read_display("Figure2AB_gene_counts_expression_statistics.tsv")
  fig12_require_columns(genes, c("gene", "state_AB_MC24_strict", "tpm_sum_06",
                                 "expression_log10_TPM_plus_1", "jitter_y"), "Figure 2B")
  fig12_require_columns(expression_stats, c("state", "genes", "mean_log10_TPM_plus_1"), "Figure 2B summaries")
  stopifnot(nrow(genes) == 20449L, !anyDuplicated(genes$gene),
            all(is.finite(genes$expression_log10_TPM_plus_1)),
            all(is.finite(genes$jitter_y)),
            all(genes$tpm_sum_06 >= 0),
            sum(genes$expression_log10_TPM_plus_1 > 3.5) == 42L,
            max(abs(log10(genes$tpm_sum_06 + 1) - genes$expression_log10_TPM_plus_1)) < 1e-12)
  genes$state <- factor(genes$state_AB_MC24_strict, levels = state_levels)
  expression_stats$state <- factor(expression_stats$state, levels = state_levels)
  stopifnot(!anyNA(genes$state), !anyNA(expression_stats$state),
            identical(as.integer(table(genes$state)), as.integer(state_counts)))
  expression_stats <- expression_stats[order(expression_stats$state), , drop = FALSE]
  stopifnot(identical(as.integer(expression_stats$genes), as.integer(state_counts)))
  mean_check <- vapply(state_levels, function(s) {
    mean(genes$expression_log10_TPM_plus_1[genes$state == s])
  }, numeric(1))
  stopifnot(max(abs(mean_check - expression_stats$mean_log10_TPM_plus_1)) < 1e-13)
  # Archived jitter was ordered high/high=0 through low/low=3, top to bottom.
  # Convert that coordinate to R's bottom-to-top categorical positions without resampling.
  genes$jitter_x <- 4 - genes$jitter_y
  stopifnot(all(abs(genes$jitter_x - as.integer(genes$state)) < 0.2))
  counts <- data.frame(state = factor(state_levels, levels = state_levels), n = as.integer(state_counts))

  p2a <- ggplot2::ggplot(counts, ggplot2::aes(y = state, x = n, fill = state)) +
    ggplot2::geom_col(color = "black", width = 0.8, alpha = 0.8) +
    ggplot2::scale_fill_manual(values = state_colors, guide = "none") +
    ggplot2::scale_y_discrete(labels = state_labels, drop = FALSE) +
    ggplot2::scale_x_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    ggplot2::labs(x = "Gene Count", y = NULL) +
    ggplot2::theme_minimal(base_size = 15, base_family = "sans") +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 13, lineheight = 0.9),
                   plot.margin = ggplot2::margin(40, 10, 10, 10),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  # Restore the original native-R violin estimator deliberately. No scale limit
  # removes observations before density estimation, points, or mean calculation.
  p2b <- ggplot2::ggplot(genes, ggplot2::aes(x = state, y = expression_log10_TPM_plus_1, fill = state)) +
    ggplot2::geom_point(ggplot2::aes(x = jitter_x), size = 0.3, alpha = 0.2, color = "black") +
    ggplot2::geom_violin(trim = FALSE, bw = "nrd0", adjust = 1, alpha = 0.8,
                         scale = "width", width = 1.2, position = "identity", color = "black") +
    ggplot2::geom_point(data = expression_stats,
                        ggplot2::aes(x = state, y = mean_log10_TPM_plus_1), inherit.aes = FALSE,
                        shape = 21, size = 3, fill = "white", color = "black") +
    ggplot2::coord_flip(clip = "on") +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::scale_y_continuous(breaks = 0:5) +
    ggplot2::scale_fill_manual(values = state_colors, guide = "none") +
    ggplot2::labs(x = NULL, y = expression(log[10](TPM + 1))) +
    ggplot2::theme_minimal(base_size = 15, base_family = "sans") +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.title.y = ggplot2::element_blank(),
                   legend.position = "none", plot.margin = ggplot2::margin(10, 20, 10, 0))
  violin_build <- ggplot2::ggplot_build(p2b)
  stopifnot(nrow(violin_build$data[[1]]) == nrow(genes),
            all(is.finite(violin_build$data[[1]]$y)),
            max(abs(violin_build$data[[1]]$y - genes$expression_log10_TPM_plus_1)) < 1e-14,
            nrow(violin_build$data[[3]]) == 4L,
            setequal(unique(violin_build$data[[2]]$n), as.integer(state_counts)))

  p2c <- ggplot2::ggplot() +
    ggplot2::geom_vline(xintercept = c(0, 2), linetype = "dashed", color = "gray50") +
    ggplot2::scale_x_continuous(breaks = c(-2, 0, 2, 4), labels = c("-2kb", "TSS", "TTS", "+2kb")) +
    ggplot2::labs(x = "Genomic Region (relative to gene)", y = "Mean mCG/CG",
                  color = "Methylation State", fill = "Methylation State") +
    ggplot2::theme_minimal(base_size = 16, base_family = "sans") +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   axis.line = ggplot2::element_line(color = "black"),
                   axis.ticks = ggplot2::element_line(color = "black"),
                   legend.position = "right")
  for (state in rev(state_levels)) {
    g <- f2[f2$group == state, , drop = FALSE]
    p2c <- p2c +
      ggplot2::geom_ribbon(data = g, ggplot2::aes(x = plot_x, ymin = mean_meth - sem,
                                                ymax = mean_meth + sem, fill = group),
                            alpha = 0.2, color = NA) +
      ggplot2::geom_line(data = g, ggplot2::aes(x = plot_x, y = mean_meth, color = group), linewidth = 1)
  }
  p2c <- p2c +
    ggplot2::scale_color_manual(name = "Methylation State", values = state_colors,
                                 limits = state_levels, breaks = rev(state_levels), drop = FALSE) +
    ggplot2::scale_fill_manual(name = "Methylation State", values = state_colors,
                                limits = state_levels, breaks = rev(state_levels), drop = FALSE)
  figure2 <- patchwork::wrap_plots(p2a, p2b, p2c, nrow = 1, widths = c(1.5, 1.8, 2.8)) +
    patchwork::plot_annotation(tag_levels = "A", tag_suffix = ".",
                              theme = ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold", size = 16)))

  fig12_save(figure1, "Figure1_corrected", out_dir, width = 13, height = 5)
  fig12_save(figure2, "Figure2_corrected", out_dir, width = 16, height = 5)
  profile_columns <- c("group", "bin_global", "mean_meth", "sem", "n_finite", "n_total")
  qa_profiles <- rbind(data.frame(figure = "Figure1", specimen = "MC09", f1[profile_columns]),
                       data.frame(figure = "Figure2C", specimen = "MC24", f2[profile_columns]))
  qa_groups <- rbind(data.frame(figure = "Figure1", group = expression_levels,
                                genes = as.integer(expression_counts)),
                     data.frame(figure = "Figure2", group = state_levels,
                                genes = as.integer(state_counts)))
  qa_expression <- data.frame(state = state_levels, genes = as.integer(state_counts),
                               archived_mean = expression_stats$mean_log10_TPM_plus_1,
                               checked_mean = unname(mean_check),
                               density_method = "ggplot2 stat_ydensity: Gaussian, bw=nrd0, adjust=1, trim=FALSE, scale=width")
  fig12_write_tsv(qa_profiles, file.path(out_dir, "Figures1_2_profile_numerical_QA.tsv"))
  fig12_write_tsv(qa_groups, file.path(out_dir, "Figures1_2_group_numerical_QA.tsv"))
  fig12_write_tsv(qa_expression, file.path(out_dir, "Figure2B_expression_numerical_QA.tsv"))
  invisible(list(figures = c("Figure1_corrected.pdf", "Figure2_corrected.pdf"),
                  profile_rows = nrow(qa_profiles), expression_genes = nrow(genes),
                  expression_genes_above_3p5 = sum(genes$expression_log10_TPM_plus_1 > 3.5)))
}

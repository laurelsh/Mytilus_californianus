# Draw Figures 4 and S3 from the completed, verified DSS plotting tables.
# This module does not fit DSS, adjust P values, classify trends, standardize
# methylation, or select another set of display loci. All numerical values and
# display selections are read from the archived corrected result.
#
# The original ggplot2/pheatmap styling is restored around those fixed values.
# This file is sourced by render_figures.R, which supplies a fresh output folder.

dss_style_read_table <- function(path) {
  if (!file.exists(path)) stop("Missing figure input: ", path)
  con <- if (grepl("\\.gz$", path)) gzfile(path, open = "rt") else file(path, open = "rt")
  on.exit(close(con), add = TRUE)
  read.delim(con, check.names = FALSE, stringsAsFactors = FALSE,
             na.strings = c("NA", "NaN", ""), quote = "", comment.char = "")
}

dss_style_assert <- function(ok, message) {
  if (!isTRUE(ok)) stop("Figure 4/S3 input check failed: ", message, call. = FALSE)
}

dss_style_same_numeric <- function(x, y, tolerance = 1e-14) {
  if (!identical(dim(x), dim(y)) || length(x) != length(y)) return(FALSE)
  # Matrix subsets have different row names; raw and z matrices also have
  # different column names. Compare values and missingness independently of
  # those display labels, after checking the actual identifiers separately.
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (!identical(is.na(x), is.na(y))) return(FALSE)
  finite <- is.finite(x) & is.finite(y)
  if (!identical(is.finite(x), is.finite(y))) return(FALSE)
  all(abs(x[finite] - y[finite]) <= tolerance)
}

dss_style_order_rows <- function(x, column, levels) {
  dss_style_assert(nrow(x) == length(levels) &&
                     !anyDuplicated(x[[column]]) &&
                     setequal(x[[column]], levels),
                   paste("Expected exactly one row for each", column))
  x[match(levels, x[[column]]), , drop = FALSE]
}

dss_style_write_table <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

dss_style_save_plot <- function(plot, out_dir, stem, width, height) {
  pdf_path <- file.path(out_dir, paste0(stem, ".pdf"))
  png_path <- file.path(out_dir, paste0(stem, ".png"))
  if (any(file.exists(c(pdf_path, png_path)))) {
    stop("Refusing to overwrite an existing figure: ", stem)
  }
  ggplot2::ggsave(pdf_path, plot = plot, width = width, height = height,
                 units = "in", device = grDevices::cairo_pdf,
                 bg = "white", limitsize = FALSE)
  ggplot2::ggsave(png_path, plot = plot, width = width, height = height,
                 units = "in", device = grDevices::png, type = "cairo-png", dpi = 180,
                 bg = "white", limitsize = FALSE)
  dss_style_assert(all(file.info(c(pdf_path, png_path))$size > 0),
                   paste("Nonempty exports for", stem))
  c(pdf_path, png_path)
}

dss_style_panel_a <- function(comp, enrich, region_levels, source_colors) {
  dml <- dss_style_order_rows(
    comp[comp$background == "all_retained" & comp$source == "DML_union", , drop = FALSE],
    "region", region_levels)
  meth_source <- "Methylated_CpGs_mean_beta_ge_0.5"
  meth <- dss_style_order_rows(
    comp[comp$background == "all_retained" & comp$source == meth_source, , drop = FALSE],
    "region", region_levels)
  dss_style_assert(all(dml$universe_total == 23536296) &&
                     all(dml$selected_total == 20236) &&
                     all(meth$selected_total == 2363573),
                   "Retained, highly methylated, and union counts")
  dss_style_assert(identical(dml$universe_count, meth$universe_count),
                   "Shared all-retained universe")
  dss_style_assert(all(dml$selected_outside_universe == 0) &&
                     all(meth$selected_outside_universe == 0),
                   "Selected sets lie within the retained universe")

  a <- rbind(
    data.frame(region = region_levels, source = names(source_colors)[1],
               count = dml$universe_count, total = dml$universe_total,
               prop = dml$universe_proportion),
    data.frame(region = region_levels, source = names(source_colors)[2],
               count = meth$selected_count, total = meth$selected_total,
               prop = meth$selected_proportion),
    data.frame(region = region_levels, source = names(source_colors)[3],
               count = dml$selected_count, total = dml$selected_total,
               prop = dml$selected_proportion)
  )
  dss_style_assert(all(abs(a$prop - a$count / a$total) <= 1e-14),
                   "Archived regional proportions and denominators")
  a$region <- factor(a$region, levels = region_levels)
  a$source <- factor(a$source, levels = names(source_colors))

  # Bracket positions come from the original R figure. The labels retain the
  # corrected enrichment/depletion arrows and archived disjoint-remainder tests.
  bracket_list <- vector("list", 6L)
  k <- 0L
  for (ri in seq_along(region_levels)) {
    region <- region_levels[ri]
    base_y <- max(a$prop[a$region == region]) + 0.08
    for (j in seq_along(c(meth_source, "DML_union"))) {
      src <- c(meth_source, "DML_union")[j]
      e <- enrich[enrich$source == src & enrich$background == "all_retained" &
                    enrich$region == region, , drop = FALSE]
      dss_style_assert(nrow(e) == 1L && e$status == "OK", "One successful archived enrichment test")
      dss_style_assert(e$selected_in + e$selected_out + e$remainder_in +
                         e$remainder_out == 23536296,
                       "Disjoint enrichment-table cells sum to the retained universe")
      q <- e$q_BH_three_regions
      dss_style_assert(is.finite(q) && q >= 0 && q <= 1 &&
                         is.finite(e$OR_conditional), "Finite archived enrichment statistics")
      stars <- if (q < .001) "***" else if (q < .01) "**" else if (q < .05) "*" else "ns"
      direction <- if (e$OR_conditional > 1) "\u2191" else if (e$OR_conditional < 1) "\u2193" else "="
      k <- k + 1L
      bracket_list[[k]] <- data.frame(
        source = src, region = region, x1 = ri - 0.24,
        x2 = ri + (j - 1L) * 0.24, y = base_y + (j - 1L) * 0.09,
        label = paste0(direction, stars), OR_conditional = e$OR_conditional,
        q_BH_three_regions = q, selected_in = e$selected_in,
        selected_out = e$selected_out, remainder_in = e$remainder_in,
        remainder_out = e$remainder_out, stringsAsFactors = FALSE
      )
    }
  }
  brackets <- do.call(rbind, bracket_list)
  tick_h <- 0.015
  p <- ggplot2::ggplot(a, ggplot2::aes(region, prop, fill = source)) +
    ggplot2::geom_col(
      position = ggplot2::position_dodge2(width = 0.72, padding = 0, preserve = "single"),
      width = 0.72, color = "black", linewidth = 0.25) +
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.1f%%", 100 * prop)),
      position = ggplot2::position_dodge2(width = 0.72, preserve = "single"),
      vjust = -0.4, size = 2.3) +
    ggplot2::scale_fill_manual(values = source_colors, name = NULL, drop = FALSE) +
    ggplot2::scale_y_continuous(
      labels = scales::percent_format(accuracy = 1),
      breaks = c(0, 0.25, 0.5, 0.75, 1),
      expand = ggplot2::expansion(mult = c(0, 0.28))) +
    ggplot2::labs(x = NULL, y = "Proportion of CpGs") +
    ggplot2::theme_classic(base_size = 12, base_family = "sans") +
    ggplot2::theme(
      legend.justification = c(1, 1),
      legend.background = ggplot2::element_rect(fill = "white", color = NA),
      legend.key.size = grid::unit(3.5, "mm"),
      legend.text = ggplot2::element_text(size = 9)
    ) +
    ggplot2::geom_segment(
      data = brackets, ggplot2::aes(x = x1, xend = x2, y = y, yend = y),
      inherit.aes = FALSE, linewidth = 0.4) +
    ggplot2::geom_segment(
      data = brackets, ggplot2::aes(x = x1, xend = x1, y = y, yend = y - tick_h),
      inherit.aes = FALSE, linewidth = 0.4) +
    ggplot2::geom_segment(
      data = brackets, ggplot2::aes(x = x2, xend = x2, y = y, yend = y - tick_h),
      inherit.aes = FALSE, linewidth = 0.4) +
    ggplot2::geom_text(
      data = brackets, ggplot2::aes(x = (x1 + x2) / 2, y = y, label = label),
      inherit.aes = FALSE, vjust = -0.1, size = 3.8, fontface = "bold")
  # The syntax changed in ggplot2 3.5.0; both forms keep the same position.
  if (utils::packageVersion("ggplot2") >= "3.5.0") {
    p <- p + ggplot2::theme(legend.position = "inside", legend.position.inside = c(0.99, 0.99))
  } else {
    p <- p + ggplot2::theme(legend.position = c(0.99, 0.99))
  }
  list(plot = p, data = a, annotations = brackets)
}

dss_style_heatmap <- function(values, trends, sample_names, age_names,
                              age_colors, trend_colors, missing_color,
                              raw = FALSE, title = "") {
  dss_style_assert(nrow(values) == length(trends) && ncol(values) == length(sample_names),
                   "Heatmap dimensions and annotations agree")
  limits <- if (raw) c(0, 1) else c(-2.1, 2.1)
  finite <- values[is.finite(values)]
  dss_style_assert(length(finite) > 0L && min(finite) >= limits[1] && max(finite) <= limits[2],
                   "Every finite heatmap value lies within the displayed colour scale")
  rownames(values) <- sprintf("l%06d", seq_len(nrow(values)))
  colnames(values) <- sample_names
  row_anno <- data.frame(Trend = factor(trends, levels = names(trend_colors)),
                         row.names = rownames(values))
  col_anno <- data.frame(Age = factor(age_names, levels = names(age_colors)),
                         row.names = sample_names)
  palette <- if (raw) {
    grDevices::colorRampPalette(c("white", "black"))(255)
  } else {
    grDevices::colorRampPalette(c("#2c7bb6", "white", "#d7191c"))(255)
  }
  ticks <- if (raw) seq(0, 1, 0.2) else c(-2, -1, 0, 1, 2)
  hm <- pheatmap::pheatmap(
    values, color = palette, breaks = seq(limits[1], limits[2], length.out = 256),
    scale = "none", cluster_rows = FALSE, cluster_cols = FALSE,
    annotation_row = row_anno, annotation_col = col_anno,
    annotation_colors = list(Trend = trend_colors, Age = age_colors),
    annotation_names_row = TRUE, annotation_names_col = TRUE,
    show_rownames = FALSE, show_colnames = TRUE, fontsize = 10,
    fontsize_col = 10, angle_col = "270", border_color = NA,
    na_col = missing_color, legend_breaks = ticks,
    legend_labels = if (raw) sub("\\.0$", "", sprintf("%.1f", ticks)) else as.character(ticks),
    silent = TRUE, main = title
  )
  # pheatmap does not create a legend entry for na_col. Append a separate key,
  # rather than coding missing values as a numeric methylation level.
  key <- grid::grobTree(
    grid::rectGrob(x = grid::unit(2.5, "mm"), y = 0.5,
                   width = grid::unit(3, "mm"), height = grid::unit(3, "mm"),
                   gp = grid::gpar(fill = missing_color, col = "grey50", lwd = 0.5)),
    grid::textGrob("Missing (zero retained coverage)",
                   x = grid::unit(5.5, "mm"), y = 0.5, just = "left",
                   gp = grid::gpar(fontsize = 9, fontfamily = "sans"))
  )
  gt <- gtable::gtable_add_rows(hm$gtable, heights = grid::unit(6, "mm"), pos = -1)
  gt <- gtable::gtable_add_grob(
    gt, key, t = length(gt$heights), l = 1, b = length(gt$heights),
    r = length(gt$widths), clip = "off", name = "missing_coverage_key")
  # The heatmap remains a vector grid of individual cells. Neither numeric
  # smoothing nor raster interpolation is applied by this code.
  ggplotify::as.ggplot(gt)
}

dss_style_trajectory <- function(trajectories, means, trend_counts, trend_colors,
                                 age_levels, raw = FALSE, title = NULL) {
  value_columns <- paste0(age_levels, if (raw) "_mean" else "_class_z")
  dss_style_assert(all(is.finite(as.matrix(trajectories[, value_columns, drop = FALSE]))),
                   "All archived trajectory class means are finite")
  # Long tables retain the recorded display order and every archived value.
  # There is no new random sample and no averaging of the gray display sample.
  long <- do.call(rbind, lapply(seq_along(age_levels), function(j) {
    data.frame(locus = trajectories$locus, trend = trajectories$trend,
               age = age_levels[j], value = trajectories[[value_columns[j]]],
               stringsAsFactors = FALSE)
  }))
  long$age <- factor(long$age, levels = age_levels)
  long$trend <- factor(long$trend, levels = names(trend_colors))
  m <- means
  m$age <- factor(m$age_class, levels = age_levels)
  m$trend <- factor(m$trend, levels = names(trend_colors))
  m$value <- m[[if (raw) "mean_raw" else "mean_z"]]
  lab_n <- stats::setNames(
    sprintf("%s\n(n = %s)", names(trend_colors),
            format(trend_counts[names(trend_colors)], big.mark = ",", trim = TRUE)),
    names(trend_colors))
  p <- ggplot2::ggplot() +
    ggplot2::geom_line(
      data = long, ggplot2::aes(age, value, group = locus),
      color = "grey70", linewidth = 0.2, alpha = 0.5) +
    ggplot2::geom_line(
      data = m, ggplot2::aes(age, value, color = trend, group = trend),
      linewidth = 1.3) +
    ggplot2::facet_wrap(~ trend, nrow = 1, drop = FALSE,
                        labeller = ggplot2::as_labeller(lab_n)) +
    ggplot2::scale_color_manual(values = trend_colors, guide = "none", drop = FALSE) +
    ggplot2::scale_x_discrete(labels = c(Young = "Y", Intermediate = "I", Old = "O"),
                              drop = FALSE) +
    ggplot2::labs(
      x = "Provisional age class (Y = Young, I = Intermediate, O = Old)",
      y = if (raw) "Raw methylation (mCG/CG)" else "Methylation (z-scored)",
      title = title) +
    ggplot2::theme_classic(base_size = 12, base_family = "sans") +
    ggplot2::theme(
      strip.text = ggplot2::element_text(size = 9),
      strip.background = ggplot2::element_rect(fill = "white", color = "black", linewidth = 0.5),
      plot.title = ggplot2::element_text(size = 12, face = "bold", hjust = 0.5))
  if (raw) {
    p <- p + ggplot2::scale_y_continuous(breaks = seq(0, 1, 0.25),
                                         expand = ggplot2::expansion(mult = c(0.04, 0.04)))
  } else {
    p <- p + ggplot2::scale_y_continuous(breaks = seq(-1, 1, 0.5))
  }
  list(plot = p, drawn_trajectories = long, drawn_means = m)
}

dss_style_panel_d <- function(regions, trend_colors, region_colors) {
  d <- regions[regions$trend %in% names(trend_colors)[1:2], , drop = FALSE]
  d$trend <- factor(d$trend, levels = names(trend_colors)[1:2])
  d$region <- factor(d$region, levels = names(region_colors))
  totals <- tapply(d$proportion_within_trend, d$trend, sum)
  dss_style_assert(length(totals) == 2L && all(abs(totals - 1) <= 1e-14),
                   "Both within-trend composition bars sum to one")
  ggplot2::ggplot(d, ggplot2::aes(trend, proportion_within_trend, fill = region)) +
    ggplot2::geom_col(width = 0.6, color = "black", linewidth = 0.25) +
    ggplot2::scale_fill_manual(values = region_colors, name = "Genomic region", drop = FALSE) +
    ggplot2::scale_y_continuous(
      labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, 0.25),
      expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::labs(x = NULL, y = "Proportion within trend class") +
    ggplot2::theme_classic(base_size = 12, base_family = "sans") +
    ggplot2::theme(
      legend.position = "top", legend.justification = "left",
      legend.title = ggplot2::element_text(size = 10),
      legend.text = ggplot2::element_text(size = 9),
      legend.key.size = grid::unit(3.5, "mm"),
      legend.margin = ggplot2::margin(0, 0, 2, 0)) +
    ggplot2::guides(fill = ggplot2::guide_legend(title.position = "top", nrow = 2))
}

render_figures_4_s3 <- function(data_root, out_dir) {
  old_options <- options(digits = 17)
  on.exit(options(old_options), add = TRUE)
  packages <- c("ggplot2", "pheatmap", "patchwork", "ggplotify", "scales", "gtable")
  missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_packages)) stop("Required R packages are missing: ", paste(missing_packages, collapse = ", "))
  if (!isTRUE(capabilities("cairo"))) stop("Cairo support is required for the original PDF export style.")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  qa_dir <- file.path(out_dir, "figure_data")
  dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)
  qa_dir <- file.path(qa_dir, "figures_4_s3")
  if (dir.exists(qa_dir)) stop("Refusing to overwrite an existing Figure 4/S3 data directory.")
  dir.create(qa_dir)

  relative_inputs <- c(
    "figures_4_s3/data/DML_union_fdr05_final_plot_data.tsv.gz",
    "figures_4_s3/data/region_composition_all_and_eligibility_backgrounds.tsv",
    "figures_4_s3/data/region_enrichment_selected_vs_remainder.tsv",
    "figures_4_s3/data/figure_column_order.tsv",
    "figures_4_s3/display_data/paired_heatmap_values.tsv.gz",
    "figures_4_s3/display_data/paired_trajectory_values.tsv.gz",
    "figures_4_s3/display_data/heatmap_display_loci.tsv",
    "figures_4_s3/display_data/trajectory_display_loci.tsv",
    "figures_4_s3/display_data/DML_publication_region_composition_within_trend.tsv",
    "figures_4_s3/display_data/DML_publication_age_trajectory_means.tsv"
  )
  input_paths <- file.path(data_root, relative_inputs)
  dss_style_assert(all(file.exists(input_paths)), "All fixed source tables are present")
  input_hash_before <- unname(tools::md5sum(input_paths))
  x <- lapply(input_paths, dss_style_read_table)
  names(x) <- basename(input_paths)
  union <- x[["DML_union_fdr05_final_plot_data.tsv.gz"]]
  comp <- x[["region_composition_all_and_eligibility_backgrounds.tsv"]]
  enrich <- x[["region_enrichment_selected_vs_remainder.tsv"]]
  columns <- x[["figure_column_order.tsv"]]
  heat <- x[["paired_heatmap_values.tsv.gz"]]
  traj <- x[["paired_trajectory_values.tsv.gz"]]
  heat_ids <- x[["heatmap_display_loci.tsv"]]
  traj_ids <- x[["trajectory_display_loci.tsv"]]
  regions <- x[["DML_publication_region_composition_within_trend.tsv"]]
  means <- x[["DML_publication_age_trajectory_means.tsv"]]

  sample_names <- c("MC09", "MC24", "MC14", "MC15", "MC18", "MC19")
  age_levels <- c("Young", "Intermediate", "Old")
  age_names <- rep(age_levels, each = 2)
  trend_levels <- c("Increasing", "Decreasing", "Flat/Irregular")
  region_levels <- c("Gene Body", "5' Regulatory Region", "Intergenic")
  trend_counts <- c(Increasing = 1506L, Decreasing = 1910L, "Flat/Irregular" = 16820L)
  age_colors <- c(Young = "#9ECAE1", Intermediate = "#4292C6", Old = "#08519C")
  trend_colors <- c(Increasing = "#D55E00", Decreasing = "#009E73", "Flat/Irregular" = "#999999")
  source_colors <- c("All retained CpGs" = "#BBBBBB", "Highly methylated CpGs" = "#E69F00", DMLs = "#0072B2")
  region_colors <- c("Gene Body" = "#CC79A7", "5' Regulatory Region" = "#E69F00", Intergenic = "#56B4E9")
  missing_color <- "#F6EAC1"

  dss_style_assert(nrow(union) == 20236L && !anyDuplicated(union$locus) &&
                     !anyDuplicated(union$row_index), "The unchanged 20,236-locus union")
  dss_style_assert(setequal(union$trend, trend_levels) &&
                     setequal(union$region, region_levels),
                   "The accepted trend and genomic-region labels")
  observed_counts <- table(factor(union$trend, levels = trend_levels))
  dss_style_assert(identical(as.integer(observed_counts), as.integer(trend_counts)),
                   "Accepted 1,506 / 1,910 / 16,820 trend counts")
  changed <- union$trend != union$native_trend
  dss_style_assert(sum(changed) == 3L &&
                     all(union$native_trend[changed] == "Decreasing") &&
                     all(union$trend[changed] == "Flat/Irregular"),
                   "The three previously accepted numerical-tie classifications")
  dss_style_assert(identical(columns$manuscript_label, sample_names) &&
                     identical(columns$group, age_names), "The six-specimen age-ordered columns")
  dss_style_assert(nrow(heat) == 6000L && nrow(traj) == 1200L &&
                     !anyDuplicated(heat$locus) && !anyDuplicated(traj$locus),
                   "Fixed 6,000 heatmap and 1,200 trajectory loci")
  dss_style_assert(identical(heat$locus, heat_ids$locus) &&
                     identical(heat$row_index, heat_ids$row_index) &&
                     identical(heat$trend, heat_ids$trend) &&
                     identical(as.integer(heat_ids$display_row), seq_len(6000L)),
                   "Exact heatmap identifiers and recorded row order")
  dss_style_assert(identical(traj$locus, traj_ids$locus) &&
                     identical(traj$row_index, traj_ids$row_index) &&
                     identical(traj$trend, traj_ids$trend),
                   "Exact trajectory identifiers and recorded row order")
  dss_style_assert(identical(as.integer(table(factor(traj$trend, levels = trend_levels))),
                              rep(400L, 3L)), "Exactly 400 gray trajectories per trend")
  dss_style_assert(identical(as.integer(table(factor(heat$trend, levels = trend_levels))),
                              c(443L, 551L, 5006L)), "Unchanged heatmap display trend counts")

  heat_match <- match(heat$locus, union$locus)
  traj_match <- match(traj$locus, union$locus)
  dss_style_assert(!anyNA(heat_match) && !anyNA(traj_match), "All display loci belong to the union")
  dss_style_assert(identical(heat$trend, union$trend[heat_match]) &&
                     identical(traj$trend, union$trend[traj_match]) &&
                     identical(heat$row_index, union$row_index[heat_match]) &&
                     identical(traj$row_index, union$row_index[traj_match]),
                   "Display loci preserve their accepted identities and classifications")
  raw_columns <- paste0(sample_names, "_raw_beta")
  z_columns <- paste0(sample_names, "_sample_z")
  raw_values <- as.matrix(heat[, raw_columns, drop = FALSE])
  z_values <- as.matrix(heat[, z_columns, drop = FALSE])
  dss_style_assert(dss_style_same_numeric(
    raw_values, as.matrix(union[heat_match, raw_columns, drop = FALSE])) &&
      dss_style_same_numeric(z_values, as.matrix(union[heat_match, z_columns, drop = FALSE])),
    "Raw and standardized heatmap values are the archived union values")
  dss_style_assert(identical(unname(is.na(raw_values)), unname(is.na(z_values))) &&
                     sum(is.na(raw_values)) == 3476L && sum(is.finite(raw_values)) == 32524L,
                   "The same 3,476 missing heatmap cells are retained on both scales")
  dss_style_assert(!any(is.infinite(raw_values)) && !any(is.infinite(z_values)),
                   "No infinite heatmap entries")
  trajectory_columns <- c(paste0(age_levels, "_mean"), paste0(age_levels, "_class_z"))
  dss_style_assert(dss_style_same_numeric(
    as.matrix(traj[, trajectory_columns, drop = FALSE]),
    as.matrix(union[traj_match, trajectory_columns, drop = FALSE])),
    "Gray trajectory values are unchanged archived values")
  dss_style_assert(all(is.finite(as.matrix(union[, trajectory_columns, drop = FALSE]))),
                   "All full-union raw and standardized class means remain finite")

  # These are verification calculations only. The plotted colored lines use the
  # archived full-class means in 'means', never a new fit or a display-sample mean.
  dss_style_assert(nrow(means) == 9L && nrow(regions) == 9L,
                   "Complete fixed trajectory and region summary tables")
  for (trend in trend_levels) {
    g <- union[union$trend == trend, , drop = FALSE]
    m <- dss_style_order_rows(means[means$trend == trend, , drop = FALSE], "age_class", age_levels)
    dss_style_assert(all(m$loci_in_class == trend_counts[trend]) &&
                       all(m$finite_raw == nrow(g)) && all(m$finite_z == nrow(g)),
                     "Full-class line denominators")
    dss_style_assert(all(abs(m$mean_raw - vapply(paste0(age_levels, "_mean"),
                       function(nm) mean(g[[nm]]), numeric(1))) <= 1e-14) &&
                       all(abs(m$mean_z - vapply(paste0(age_levels, "_class_z"),
                       function(nm) mean(g[[nm]]), numeric(1))) <= 1e-14),
                     "Archived colored means use all full-class values")
    rr <- dss_style_order_rows(regions[regions$trend == trend, , drop = FALSE], "region", region_levels)
    dss_style_assert(identical(as.integer(rr$N),
                              as.integer(table(factor(g$region, levels = region_levels)))) &&
                       all(rr$trend_total == nrow(g)) &&
                       all(abs(rr$proportion_within_trend - rr$N / rr$trend_total) <= 1e-14),
                     "Within-trend composition retains its full-class denominator")
  }

  panel_a <- dss_style_panel_a(comp, enrich, region_levels, source_colors)
  panel_b <- dss_style_heatmap(z_values, heat$trend, sample_names, age_names,
                               age_colors, trend_colors, missing_color, raw = FALSE)
  panel_c <- dss_style_trajectory(traj, means, trend_counts, trend_colors, age_levels, raw = FALSE)
  panel_d <- dss_style_panel_d(regions, trend_colors, region_colors)
  top <- patchwork::wrap_plots(panel_a$plot, panel_b, nrow = 1, widths = c(1, 1.08))
  bottom <- patchwork::wrap_plots(panel_c$plot, panel_d, nrow = 1, widths = c(1.7, 1))
  fig4 <- patchwork::wrap_plots(top, bottom, ncol = 1, heights = c(1, 0.92)) +
    patchwork::plot_annotation(tag_levels = "A")
  fig4 <- fig4 & ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold", size = 16, family = "sans"))
  output_files <- dss_style_save_plot(fig4, out_dir, "Figure_4_corrected", 12.5, 8.5)

  raw_heatmap <- dss_style_heatmap(raw_values, heat$trend, sample_names, age_names,
                                   age_colors, trend_colors, missing_color, raw = TRUE,
                                   title = "Raw mCG/CG (0-1)")
  raw_trajectory <- dss_style_trajectory(
    traj, means, trend_counts, trend_colors, age_levels, raw = TRUE,
    title = "Raw age-class methylation trajectories")
  figs3 <- patchwork::wrap_plots(raw_heatmap, raw_trajectory$plot, nrow = 1,
                                widths = c(1.1, 1.35)) +
    patchwork::plot_annotation(tag_levels = "A")
  figs3 <- figs3 & ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold", size = 16, family = "sans"))
  output_files <- c(output_files,
                    dss_style_save_plot(figs3, out_dir, "Figure_S3_corrected", 13, 6))

  dss_style_write_table(panel_a$data, file.path(qa_dir, "Figure4A_plotted_proportions.tsv"))
  dss_style_write_table(panel_a$annotations, file.path(qa_dir, "Figure4A_archived_enrichment_annotations.tsv"))
  dss_style_write_table(heat_ids, file.path(qa_dir, "Figure4B_S3A_fixed_display_identifiers.tsv"))
  dss_style_write_table(traj_ids, file.path(qa_dir, "Figure4C_S3B_fixed_display_identifiers.tsv"))
  dss_style_write_table(means, file.path(qa_dir, "Figure4C_S3B_archived_full_class_means.tsv"))
  dss_style_write_table(regions, file.path(qa_dir, "Figure4D_archived_within_trend_composition.tsv"))
  input_hash_after <- unname(tools::md5sum(input_paths))
  dss_style_assert(identical(input_hash_before, input_hash_after), "All source files remain byte-identical")
  dss_style_write_table(data.frame(path = relative_inputs, MD5_before = input_hash_before,
                                    MD5_after = input_hash_after, stringsAsFactors = FALSE),
                        file.path(qa_dir, "source_preservation.tsv"))
  checks <- data.frame(
    check = c("union_loci", "increasing_loci", "decreasing_loci", "flat_irregular_loci",
              "heatmap_loci", "heatmap_finite_cells", "heatmap_missing_cells",
              "increasing_heatmap_rows", "decreasing_heatmap_rows", "flat_irregular_heatmap_rows",
              "gray_trajectories_per_trend", "heatmap_display_order_unchanged",
              "trajectory_display_order_unchanged", "full_class_means_unchanged",
              "source_files_unchanged", "new_fits_run", "new_display_samples_drawn"),
    observed = c("20236", "1506", "1910", "16820", "6000", "32524", "3476",
                 "443", "551", "5006", "400", "TRUE", "TRUE", "TRUE", "TRUE", "0", "0"),
    passed = TRUE, stringsAsFactors = FALSE)
  dss_style_write_table(checks, file.path(qa_dir, "numerical_preservation_checks.tsv"))
  invisible(list(files = output_files, checks = checks, required_inputs = relative_inputs,
                  figure_data_directory = qa_dir))
}

# Plotting-only restoration of the original R Figure S1 style.
# Input population, archived log values and archived Spearman results are fixed.
# This module deliberately restores ggplot2::stat_density_2d's R/MASS density
# recipe. It does not reproduce the intervening SciPy Scott-covariance KDE.
# See S1_S4_density_method.txt written beside the rendered figures.

render_figures_s1_s4 <- function(data_root, out_dir) {
  r_s1_packages <- c("ggplot2", "patchwork", "viridisLite", "MASS")
  r_s1_missing <- r_s1_packages[!vapply(r_s1_packages, requireNamespace,
                                      quietly = TRUE, FUN.VALUE = logical(1))]
  if (length(r_s1_missing)) {
    stop("Missing R plotting packages: ", paste(r_s1_missing, collapse = ", "))
  }
  if (!capabilities("cairo")) stop("This renderer requires Cairo PDF/PNG support.")
  r_s1_data_dir <- file.path(normalizePath(data_root, mustWork = TRUE),
                             "figures_s1", "data")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_dir <- normalizePath(out_dir, mustWork = TRUE)
  if (identical(out_dir, normalizePath(r_s1_data_dir, mustWork = TRUE))) {
    stop("Choose an output directory separate from the scientific source data.")
  }

  r_s1_expected <- data.frame(
    key = c("primary_CDS", "primary_Promoter", "sensitivity_CDS", "sensitivity_Promoter"),
    analysis = c(rep("primary_one_transcript_per_gene", 2),
                 rep("all_transcripts_sensitivity", 2)),
    region = rep(c("CDS", "Promoter"), 2),
    n = c(21639L, 18606L, 42967L, 35965L),
    genes = c(21639L, 18606L, 21705L, 19223L),
    native_rho = c(-0.74780355176592339, -0.39890734476380191,
                   -0.70619189183040498, -0.519311431573099),
    md5 = c("b479ca0162f1cb4405bab689f7fae1da", "b7070ee4fa744590e6c990c5ce40fb7c",
            "b716da38282b974b7afe15b8a58aac2b", "b33a00494f2cf692b494fcefcae5e362"),
    stringsAsFactors = FALSE
  )
  r_s1_expected$file <- paste0("S1_", r_s1_expected$key, "_verified_plot_data.tsv.gz")
  r_s1_summary_file <- file.path(r_s1_data_dir, "S1_verified_correlation_summary.tsv")
  r_s1_paths <- c(file.path(r_s1_data_dir, r_s1_expected$file), r_s1_summary_file)
  if (!all(file.exists(r_s1_paths))) stop("A verified S1 source table is missing.")
  r_s1_expected_md5 <- c(r_s1_expected$md5, "fd86f31e2f3fb1b0ceea3b84ef302032")
  r_s1_before <- unname(tools::md5sum(r_s1_paths))
  if (!identical(r_s1_before, r_s1_expected_md5)) {
    stop("S1 source bytes differ from the verified tables. No figures rendered.")
  }
  r_s1_summary <- read.delim(r_s1_summary_file, stringsAsFactors = FALSE,
                             check.names = FALSE, colClasses = "character")
  r_s1_y_col <- "log10_mean_percent_plus_1e_minus_6"
  r_s1_xlim <- list(primary = c(-0.055, 2.75), sensitivity = c(-0.082, 4.1))
  r_s1_ylim <- c(-2.4, 2.25)

  # A local writer with explicit 17-digit numeric serialization. It does not
  # change the session's global options or modify the archived input strings.
  r_s1_write_tsv <- function(x, path, compress = FALSE) {
    r_s1_serialized <- x
    for (r_s1_col in names(r_s1_serialized)) {
      if (is.numeric(r_s1_serialized[[r_s1_col]])) {
        r_s1_serialized[[r_s1_col]] <- vapply(
          r_s1_serialized[[r_s1_col]],
          function(z) if (is.na(z)) "NA" else sprintf("%.17g", z),
          FUN.VALUE = character(1)
        )
      }
    }
    r_s1_con <- if (compress) gzfile(path, open = "wt") else file(path, open = "wt")
    on.exit(close(r_s1_con), add = TRUE)
    write.table(r_s1_serialized, r_s1_con, sep = "\t", quote = FALSE,
                row.names = FALSE, na = "NA")
  }

  r_s1_tables <- list()
  r_s1_grids <- list()
  r_s1_contour_levels <- list()
  r_s1_qa <- list()
  r_s1_density_qa <- list()

  for (r_s1_i in seq_len(nrow(r_s1_expected))) {
    r_s1_e <- r_s1_expected[r_s1_i, , drop = FALSE]
    r_s1_scope <- if (grepl("^primary_", r_s1_e$key)) "primary" else "sensitivity"
    r_s1_con <- gzfile(r_s1_paths[r_s1_i], open = "rt")
    r_s1_d <- tryCatch(
      read.delim(r_s1_con, stringsAsFactors = FALSE, check.names = FALSE,
                 colClasses = "character"),
      finally = close(r_s1_con)
    )
    r_s1_required <- c("gene_id", "transcript_id", "region", "CpG_oe",
                        "mean_percent", r_s1_y_col, "included")
    if (!all(r_s1_required %in% names(r_s1_d))) stop("Missing columns for ", r_s1_e$key)
    # Parse the archived native-R decimals directly. Do not recompute log10.
    r_s1_d$x <- as.numeric(r_s1_d$CpG_oe)
    r_s1_d$y <- as.numeric(r_s1_d[[r_s1_y_col]])
    r_s1_percent <- as.numeric(r_s1_d$mean_percent)
    r_s1_inside <- r_s1_d$x > r_s1_xlim[[r_s1_scope]][1] &
      r_s1_d$x < r_s1_xlim[[r_s1_scope]][2] &
      r_s1_d$y > r_s1_ylim[1] & r_s1_d$y < r_s1_ylim[2]
    r_s1_s <- r_s1_summary[r_s1_summary$analysis == r_s1_e$analysis &
                            r_s1_summary$region == r_s1_e$region, , drop = FALSE]
    if (nrow(r_s1_s) != 1L) stop("Non-unique archived summary for ", r_s1_e$key)
    r_s1_rho <- as.numeric(r_s1_s$native_R_Spearman_rho)
    r_s1_checks <- c(
      row_count = nrow(r_s1_d) == r_s1_e$n,
      unique_gene_count = length(unique(r_s1_d$gene_id)) == r_s1_e$genes,
      unique_transcripts = !anyDuplicated(r_s1_d$transcript_id),
      archived_inclusion = all(tolower(r_s1_d$included) == "true"),
      panel_region = all(r_s1_d$region == r_s1_e$region),
      finite_coordinates = all(is.finite(r_s1_d$x) & is.finite(r_s1_d$y)),
      nonnegative_CpG_oe = all(r_s1_d$x >= 0),
      positive_valid_percent = all(is.finite(r_s1_percent) &
                                    r_s1_percent > 0 & r_s1_percent <= 100),
      all_points_inside_axes = all(r_s1_inside),
      archived_rho_unchanged = identical(r_s1_rho, r_s1_e$native_rho),
      summary_records_match = as.integer(r_s1_s$records) == r_s1_e$n,
      summary_genes_match = as.integer(r_s1_s$unique_genes) == r_s1_e$genes
    )
    if (r_s1_scope == "primary") {
      r_s1_checks <- c(r_s1_checks, one_row_per_gene = !anyDuplicated(r_s1_d$gene_id))
    }
    if (!all(r_s1_checks)) {
      stop("S1 input check failed for ", r_s1_e$key, ": ",
           paste(names(r_s1_checks)[!r_s1_checks], collapse = ", "))
    }
    r_s1_qa[[r_s1_e$key]] <- data.frame(
      panel = r_s1_e$key, check = names(r_s1_checks), passed = unname(r_s1_checks),
      records = nrow(r_s1_d), unique_genes = length(unique(r_s1_d$gene_id)),
      native_R_Spearman_rho = r_s1_rho, displayed_rho = sprintf("%.3f", r_s1_rho),
      x_min = min(r_s1_d$x), x_max = max(r_s1_d$x),
      y_min = min(r_s1_d$y), y_max = max(r_s1_d$y),
      distinct_native_log_values = length(unique(r_s1_d$y)),
      rho_recalculated = FALSE, stringsAsFactors = FALSE
    )
    r_s1_tables[[r_s1_e$key]] <- r_s1_d

    # Use ggplot2's original R density recipe (MASS::kde2d) once per panel.
    # No axis limits are supplied to a scale, so every verified row reaches
    # the density calculation. Coordinates only set the visible window later.
    # The exact generated density grid is exported for reproducibility.
    r_s1_density_plot <- ggplot2::ggplot(r_s1_d, ggplot2::aes(x = x, y = y)) +
      ggplot2::stat_density_2d(contour = FALSE, n = 200)
    r_s1_grid <- ggplot2::ggplot_build(r_s1_density_plot)$data[[1]]
    if (!all(c("x", "y", "density") %in% names(r_s1_grid)) ||
        nrow(r_s1_grid) != 40000L ||
        !all(is.finite(r_s1_grid$x) & is.finite(r_s1_grid$y) &
             is.finite(r_s1_grid$density)) || any(r_s1_grid$density < 0)) {
      stop("Invalid R density grid for ", r_s1_e$key)
    }
    r_s1_grid <- r_s1_grid[, c("x", "y", "density"), drop = FALSE]
    r_s1_grids[[r_s1_e$key]] <- r_s1_grid
    r_s1_write_tsv(r_s1_grid,
      file.path(out_dir, paste0("S1_S4_", r_s1_e$key, "_R_density_grid.tsv.gz")),
      compress = TRUE)
    # A contour layer on this fixed grid is equivalent to the contour stage of
    # stat_density_2d. Using the same grid avoids two independent KDE calls.
    r_s1_level_plot <- ggplot2::ggplot(r_s1_grid,
      ggplot2::aes(x = x, y = y, z = density)) +
      ggplot2::stat_contour(ggplot2::aes(fill = ggplot2::after_stat(level)),
                            geom = "polygon", bins = 10)
    r_s1_levels <- sort(unique(ggplot2::ggplot_build(r_s1_level_plot)$data[[1]]$level))
    if (!length(r_s1_levels) || !all(is.finite(r_s1_levels))) {
      stop("No finite density contours for ", r_s1_e$key)
    }
    r_s1_contour_levels[[r_s1_e$key]] <- r_s1_levels
    r_s1_density_qa[[r_s1_e$key]] <- data.frame(
      panel = r_s1_e$key, observations_used = nrow(r_s1_d), grid_rows = nrow(r_s1_grid),
      grid_n_x = length(unique(r_s1_grid$x)), grid_n_y = length(unique(r_s1_grid$y)),
      grid_x_min = min(r_s1_grid$x), grid_x_max = max(r_s1_grid$x),
      grid_y_min = min(r_s1_grid$y), grid_y_max = max(r_s1_grid$y),
      max_density = max(r_s1_grid$density), contour_bins_requested = 10L,
      contour_levels = paste(sprintf("%.17g", r_s1_levels), collapse = ";"),
      MASS_bandwidth_nrd_x = MASS::bandwidth.nrd(r_s1_d$x),
      MASS_bandwidth_nrd_y = MASS::bandwidth.nrd(r_s1_d$y),
      effective_gaussian_sd_x = MASS::bandwidth.nrd(r_s1_d$x) / 4,
      effective_gaussian_sd_y = MASS::bandwidth.nrd(r_s1_d$y) / 4,
      stringsAsFactors = FALSE
    )
  }

  # A common continuous density scale is shared by all four corrected panels.
  # Each panel uses the original ten-bin R contour recipe; numerical levels,
  # rather than normalized density, determine the shared viridis colors.
  r_s1_density_limits <- range(unlist(r_s1_contour_levels, use.names = FALSE))
  r_s1_make_panel <- function(key, show_y = TRUE) {
    r_s1_d <- r_s1_tables[[key]]
    r_s1_g <- r_s1_grids[[key]]
    r_s1_e <- r_s1_expected[r_s1_expected$key == key, , drop = FALSE]
    r_s1_scope <- if (grepl("^primary_", key)) "primary" else "sensitivity"
    r_s1_x <- r_s1_xlim[[r_s1_scope]]
    r_s1_title <- if (r_s1_e$region == "CDS") "CDS" else "1-kb promoter"
    r_s1_label_x <- r_s1_x[2] - 0.04 * diff(r_s1_x)
    r_s1_rho_y <- r_s1_ylim[2] - 0.05 * diff(r_s1_ylim)
    r_s1_count_y <- r_s1_ylim[2] - 0.16 * diff(r_s1_ylim)
    r_s1_n_label <- if (r_s1_scope == "primary") {
      paste0(format(r_s1_e$n, big.mark = ",", scientific = FALSE, trim = TRUE), " genes")
    } else {
      paste0(format(r_s1_e$n, big.mark = ",", scientific = FALSE, trim = TRUE),
             " transcripts\n", format(r_s1_e$genes, big.mark = ",", scientific = FALSE,
                                       trim = TRUE), " genes")
    }
    r_s1_plot <- ggplot2::ggplot() +
      # Retain the corrected figure's all-observation gray points so isolated
      # observations remain visible outside the descriptive density contours.
      ggplot2::geom_point(data = r_s1_d, ggplot2::aes(x = x, y = y),
                           shape = 16, size = 0.28, alpha = 0.12, color = "grey30") +
      ggplot2::stat_contour(data = r_s1_g,
        ggplot2::aes(x = x, y = y, z = density, fill = ggplot2::after_stat(level)),
        geom = "polygon", bins = 10, alpha = 0.40, color = NA) +
      ggplot2::geom_contour(data = r_s1_g,
        ggplot2::aes(x = x, y = y, z = density, color = ggplot2::after_stat(level)),
        bins = 10, linewidth = 0.9) +
      ggplot2::annotate("text", x = r_s1_label_x, y = r_s1_rho_y,
        label = sprintf("rho == %.3f", r_s1_e$native_rho), parse = TRUE,
        hjust = 1, vjust = 1, size = 6, fontface = "italic", color = "black",
        family = "DejaVu Sans") +
      ggplot2::annotate("text", x = r_s1_label_x, y = r_s1_count_y,
        label = r_s1_n_label, hjust = 1, vjust = 1, size = 3.3,
        lineheight = 1.1, color = "black", family = "DejaVu Sans") +
      ggplot2::coord_cartesian(xlim = r_s1_x, ylim = r_s1_ylim, expand = FALSE) +
      ggplot2::scale_x_continuous(
        breaks = if (r_s1_scope == "primary") seq(0, 2.5, 0.5) else seq(0, 4, 1)) +
      ggplot2::scale_y_continuous(breaks = seq(-2, 2, 1)) +
      ggplot2::scale_fill_viridis_c(option = "D",
        name = "Density", limits = r_s1_density_limits) +
      ggplot2::scale_color_viridis_c(option = "D",
        limits = r_s1_density_limits, guide = "none") +
      ggplot2::guides(fill = ggplot2::guide_colorbar(
        ticks = TRUE, ticks.colour = "black", barwidth = grid::unit(5, "mm"),
        barheight = grid::unit(40, "mm"), frame.colour = "black")) +
      ggplot2::theme_minimal(base_size = 14, base_family = "DejaVu Sans") +
      ggplot2::theme(
        plot.title = ggplot2::element_text(size = 22, hjust = 0.5),
        axis.title.y = ggplot2::element_text(size = 12),
        panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.5),
        legend.position = "right") +
      ggplot2::labs(title = r_s1_title,
        x = "CpG observed/expected (CpG o/e)",
        y = expression("Mean methylation (" * log[10] * "[percent + " * 10^{-6} * "])"))
    if (!show_y) r_s1_plot <- r_s1_plot + ggplot2::theme(axis.title.y = ggplot2::element_blank())
    # The first built layer is the all-observation point layer. It must contain
    # all verified coordinates exactly, with no scale-based row censoring.
    r_s1_built <- ggplot2::ggplot_build(r_s1_plot)
    r_s1_point_data <- r_s1_built$data[[1]]
    if (nrow(r_s1_point_data) != nrow(r_s1_d) ||
        !identical(r_s1_point_data$x, r_s1_d$x) ||
        !identical(r_s1_point_data$y, r_s1_d$y)) {
      stop("A point changed or disappeared while plotting ", key)
    }
    r_s1_plot
  }

  r_s1_outputs <- character()
  for (r_s1_scope in c("primary", "sensitivity")) {
    r_s1_a <- r_s1_make_panel(paste0(r_s1_scope, "_CDS"), show_y = TRUE)
    r_s1_b <- r_s1_make_panel(paste0(r_s1_scope, "_Promoter"), show_y = FALSE)
    r_s1_combined <- patchwork::wrap_plots(r_s1_a, r_s1_b, nrow = 1, guides = "collect") +
      patchwork::plot_annotation(tag_levels = list(c("A", "B")))
    r_s1_combined <- r_s1_combined & ggplot2::theme(
      plot.tag = ggplot2::element_text(size = 22, face = "bold"),
      plot.tag.position = c(0.015, 0.99),
      plot.margin = ggplot2::margin(9, 9, 9, 9, unit = "pt")
    )
    r_s1_stem <- if (r_s1_scope == "primary") "Figure_S1_corrected" else
      "Figure_S4_all_transcripts_sensitivity"
    r_s1_pdf <- file.path(out_dir, paste0(r_s1_stem, ".pdf"))
    r_s1_png <- file.path(out_dir, paste0(r_s1_stem, ".png"))
    ggplot2::ggsave(r_s1_pdf, r_s1_combined, device = grDevices::cairo_pdf,
                     width = 10, height = 5, units = "in", bg = "white",
                     family = "DejaVu Sans")
    ggplot2::ggsave(r_s1_png, r_s1_combined, device = grDevices::png,
                     width = 10, height = 5, units = "in", dpi = 180,
                     type = "cairo-png", bg = "white")
    r_s1_outputs <- c(r_s1_outputs, r_s1_pdf, r_s1_png)
  }

  r_s1_after <- unname(tools::md5sum(r_s1_paths))
  if (!identical(r_s1_before, r_s1_after)) stop("A scientific source changed during rendering.")
  r_s1_write_tsv(do.call(rbind, r_s1_qa), file.path(out_dir, "S1_S4_numerical_QA.tsv"))
  r_s1_write_tsv(do.call(rbind, r_s1_density_qa), file.path(out_dir, "S1_S4_density_parameters.tsv"))
  r_s1_write_tsv(data.frame(file = basename(r_s1_paths), md5_before = r_s1_before,
                            md5_after = r_s1_after, unchanged = r_s1_before == r_s1_after),
                 file.path(out_dir, "S1_S4_input_checksums.tsv"))
  r_s1_write_tsv(data.frame(package = c("R", r_s1_packages),
    version = c(R.version.string, vapply(r_s1_packages,
      function(z) as.character(utils::packageVersion(z)), FUN.VALUE = character(1)))),
    file.path(out_dir, "S1_S4_runtime.tsv"))
  r_s1_method <- c(
    "Figure S1 and Figure S4: plotting-only restoration of the original R style.",
    "Scientific populations and all archived input bytes are unchanged.",
    "All verified observations are plotted; no cutoff, deduplication, sampling or scientific selection is applied.",
    "The archived native-R log10(mean methylation percentage + 1e-6) column is read directly. Logs and Spearman correlations are not recalculated.",
    "Displayed correlations are copied from the archived native_R_Spearman_rho summary and checked against the fixed accepted values.",
    "Descriptive density now uses ggplot2::stat_density_2d(contour=FALSE,n=200), the original R/MASS::kde2d recipe, using all observations.",
    "MASS::kde2d uses a product of axis-aligned Gaussian kernels with marginal normal-reference bandwidths; effective Gaussian SD is MASS::bandwidth.nrd/4 in each direction.",
    "This deliberately differs from the interim Python/SciPy gaussian_kde Scott rule with an empirical full covariance matrix. Contour shape and density heights can therefore change while all observations and reported correlations remain identical.",
    "The exact 200-by-200 R density grid for each panel is exported. Grid bounds follow the complete observed data range learned by ggplot2; no plotting limits censor the input.",
    "Filled polygons and line contours use the original R ten-bin contour recipe, alpha=0.40 and contour linewidth=0.9. All four panels share a continuous viridis density color scale; actual contour levels are recorded separately.",
    "Gray points retain all observations, including isolated observations outside the lowest visible density contour. Primary and sensitivity figures retain their verified full-axis extents.",
    "Themes, typography, panel borders, shared legend and 10-by-5-inch Cairo PDF canvas follow the original Figure S1 code. Figure S4 uses the same style.",
    "The title CDS and the corrected methylation-percent axis remain scientifically corrected. Multiple transcript records in Figure S4 are descriptive sensitivity observations, not independent biological replicates.",
    "PNG files are 180-dpi previews; the PDF files preserve vector points, contours and text."
  )
  writeLines(r_s1_method, file.path(out_dir, "S1_S4_density_method.txt"), useBytes = TRUE)
  invisible(list(figures = r_s1_outputs, numerical_QA = do.call(rbind, r_s1_qa),
                 density_parameters = do.call(rbind, r_s1_density_qa),
                 density_color_limits = r_s1_density_limits))
}

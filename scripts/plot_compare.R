## plot_compare.R -- the Plots tab when a comparison of donor groups is chosen, in place of the dot
## plot and the bars of the other views: Yan's Basal vs non-Basal (two figures, A and B below) and
## Chen's ER+ vs HER2+ vs TNBC (figure A only, with a column per group; B needs two groups).
## The description is Yan's.
##
## A  Paired columns. Each gene has two adjacent columns, Non-Basal | Basal, so a gene's two groups
##    are read side by side. Dot size = % of cells expressing. Dot color follows the Color option:
##    "Mean expression" is the mean in the expressing cells, on one scale for all genes and donor
##    groups (see mean_expr_limits()); the "z-scored mean" is the mean expression,
##    z-scored per gene across BOTH groups jointly (all groups x both donor groups), so colors are
##    comparable between the two columns: a gene that is higher in one is redder there. (The Table
##    z-scores each donor group on its own, which would hide that.)
## B  Bars. One panel per gene, as the bars of the All donors view but centered on 0: each group has
##    a bar of the % of its cells expressing the gene, to the right for Basal (positive) and to
##    the left for Non-Basal (negative), on a beige track that runs the whole scale. The fill of a
##    bar is colored as the dots of A.
##
## Both carry the cell counts of the two donor groups at the right, Non-Basal first, on one scale;
## the counts of groups with fewer than min_cells cells are red and bold, in the count columns
## only: the dots and bars themselves are not changed. The cubes pool cells, with no per-donor
## values, so this is descriptive, not a test.
##
## Each figure is a page of the PDF at its own size: as wide and as tall as its genes and groups
## need, up to CMP_MAX_GENES genes.

## ---- options ------------------------------------------------------------------
CMP_MIN_CELLS  <- 20              # fewer cells than this in a group: red bold count
CMP_PITCH_IN   <- 0.12            # A: a gene's panel is 3 of these wide, inches
CMP_GENE_GAP   <- 8               # between the genes' panels, pt
CMP_GAP_IN     <- 0.06            # between the two bar panels, inches
CMP_MIN_FIG_W  <- 7.6             # room for the legends along the bottom, inches
CMP_LOW_COLOUR <- "#d62728"       # color (and bold) of the counts of groups below min_cells
CMP_MAX_GENES  <- 15              # most genes a comparison lays out (MAX_PLOT_GENES for the others)

## The summary tables (summarise_genes()) of the compared groups as one, for the Table tab and its
## download, with a `donor_group` column after the Ensembl ID. `tables` is a list named by group,
## in the order of the figures.
compare_table <- function(tables) {
  d <- do.call(rbind, unname(Map(function(t, g) { t$donor_group <- g; t }, tables, names(tables))))
  d[, append(setdiff(names(d), "donor_group"), "donor_group", after = match("ensembl_id", names(d)))]
}

## tables: the output of summarise_genes() for each compared group, as a list named by group in the
##   order of the columns, all with the same genes (hence the same rows of the cubes) and groups.
## colour_by: as for dot_figure(), "mean_expr_scaled" (here the joint z-score) or
##   "mean_expr_in_expressing".
## clip_at: the z-scores (A's dots, B's bars) beyond +/- this share the end color; NULL sets the
##   limits to the observed maximum |z|.
## dot_scale: as for dot_figure(). palette: the three colors of the chosen palette.
## Returns list(a, b), each the plot with the size in inches it was laid out for; b is NULL where
## the dataset does not set `compare_bars`.
compare_figures <- function(tables, ds, level, colour_by = "mean_expr_scaled",
                            palette = palette_colours(NULL), clip_at = 2,
                            dot_scale = "fitted", labels = "names", min_cells = CMP_MIN_CELLS) {
  dset      <- DATASETS[[ds]]
  spec      <- dset$levels[[level]]
  facet_col <- spec$parent_col
  groups    <- names(tables)
  n_set     <- length(groups)
  bars_too  <- isTRUE(dset$compare_bars) && n_set == 2

  ## ---- the data: figure_groups() once per group, as the other figures do. Same groups and
  ## genes in both, so the rows come out in the same order.
  fg <- lapply(tables, figure_groups, ds = ds, level = level, labels = labels)
  fb <- fg[[1]]                      # the groups and genes, the same in all
  for (g in fg[-1])
    stopifnot(identical(levels(fb$grp$axis_lab), levels(g$grp$axis_lab)), identical(fb$genes, g$genes))
  ## stacked last group first: with two, that is the order the bars of B have always been drawn in
  d <- do.call(rbind, rev(unname(Map(function(g, name) { g$d$subtype <- name; g$d }, fg, groups))))
  d$subtype <- factor(d$subtype, levels = groups)

  ## A: z-score of the mean expression per gene across all groups together. A cell group that a
  ## donor group has no cells of stays NA and is not drawn.
  d$z_joint <- ave(d$mean_expr, d$.gene, FUN = function(x) {
    s <- sd(x, na.rm = TRUE)
    z <- if (is.na(s) || s == 0) rep(0, length(x)) else (x - mean(x, na.rm = TRUE)) / s
    z[is.na(x)] <- NA
    z
  })

  ## B: Basal to the right of 0 (positive), Non-Basal to the left (negative). The track of a gene
  ## runs to its highest % over both groups rounded up to the next 10% (a scale of its own, as in
  ## the bars of the All donors view), or 0-100% for every gene.
  fitted <- dot_scale != "100p"
  gene_max <- tapply(d$pct_expressing, d$.gene, max, na.rm = TRUE)
  gene_max <- setNames(as.numeric(gene_max), names(gene_max))   # a plain named vector, to index by name
  gene_top <- gene_max                                          # (pmax and pmin would drop the names)
  gene_top[] <- if (fitted) pmin(100, pmax(10, ceiling(gene_max / 10) * 10)) else 100
  d$.side  <- ifelse(as.integer(d$subtype) == 2, 1, -1)    # the second group to the right
  d$.track <- d$.side * unname(gene_top[as.character(d$.gene)])
  d$.bar   <- d$.side * d$pct_expressing

  ## ---- size ----
  genes  <- fb$genes
  n_gene <- length(genes)
  n_row  <- nrow(fb$grp)
  n_strp <- if (is.null(facet_col)) 0 else nlevels(d$.facet)
  row_in <- ROW_IN

  panel_h <- panel_height(n_row, n_strp)                    # the panels' height, see panel_height()
  ## The strip text runs along a facet, so a facet of few rows must hold its label: the strips get
  ## the largest size at which every label fits, at most BASE_SIZE and at least 6 pt.
  strip_pt <- BASE_SIZE
  if (isTRUE(dset$strip_codes)) strip_pt <- 0.8 * BASE_SIZE
  if (!is.null(facet_col) && !isTRUE(dset$strip_codes)) {
    rows_in  <- table(fb$grp$.facet)                        # rows in each facet
    strip_pt <- max(6, min(BASE_SIZE, vapply(names(rows_in), function(f)
      BASE_SIZE * 0.9 * (rows_in[[f]] + 0.2) * row_in / text_w(f, BASE_SIZE, 2), 0)))
  }

  ## points the dataset takes off that size, in both figures (Yan)
  if (!is.null(dset$compare_strip_trim)) strip_pt <- strip_pt - dset$compare_strip_trim

  ## ---- dot sizes: one scale for both figures so their legends read the same ----
  ## a gene's panel is one pitch wider than it has columns, so they are this far apart
  col_in  <- (n_set + 1) / n_set * CMP_PITCH_IN
  dot_max <- max(1.2, min(6, min(col_in, row_in) * 25.4 * 0.80))
  dot_rng <- c(min(0.35, dot_max / 8), dot_max)
  if (dot_scale == "100p") {
    size_lim <- 100
    size_brk <- c(0, 25, 50, 75, 100)
  } else {
    size_lim <- min(100, max(10, ceiling(max(d$pct_expressing, 0, na.rm = TRUE) / 10) * 10))
    size_brk <- seq(0, size_lim, by = if (size_lim <= 20) 5 else if (size_lim <= 50 || size_lim %% 20 != 0) 10 else 20)
  }
  size_scale <- scale_size_continuous(range = dot_rng, limits = c(0, size_lim), breaks = size_brk,
                                      name = "% expressing cells")

  ## ---- the counts of both groups at the right of a figure, as in the Plots tab: the numbers
  ## of the group shown first to the left of its bars, right-aligned, those of the second to the
  ## right of theirs. The numbers of the groups that are too small are red and bold (their bars
  ## are too short to mark). Both groups' bars share one scale: the longest bar of the two fills
  ## its panel, in whichever group it is. Returns the plots and the width they take.
  counts_for <- function() {
    n_max <- max(vapply(fg, function(g) max(g$grp$n_cells), 0))
    one <- function(grp, title, numbers_left, first) {
      grp$low <- grp$n_cells < min_cells
      cp <- count_panels(grp, facet_col)
      cp$nums$layers[[1]]$mapping$colour   <- rlang::new_quosure(quote(low))
      cp$nums$layers[[1]]$mapping$fontface <- rlang::new_quosure(quote(ifelse(low, "bold", "plain")))
      cp$nums <- cp$nums +
        scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = CMP_LOW_COLOUR), guide = "none")
      cp$bars <- suppressMessages(cp$bars + scale_x_continuous(limits = c(0, n_max), expand = c(0, 0)))
      cp$bars <- cp$bars + labs(x = sprintf(
        if (is.null(dset$compare_cells_label)) "%s\ncells" else dset$compare_cells_label, title))
      ## the gap between the two bar panels is a margin on the second: a plot_spacer() brings
      ## margins of its own, which would leave them far apart
      if (!first) cp$bars <- cp$bars + theme(plot.margin = margin(6, 0, 4, CMP_GAP_IN * 72))
      if (numbers_left) {
        ## right-aligned at the far end of the numbers' panel, NUM_GAP before the bars
        cp$nums$layers[[1]]$mapping$x <- rlang::new_quosure(1 - NUM_GAP / cp$num_w, emptyenv())
        cp$nums$layers[[1]]$aes_params$hjust <- 1
      }
      cp
    }
    lapply(seq_len(n_set), function(k) {
      cp <- one(fg[[k]]$grp, groups[k], numbers_left = n_set == 2 && k == 1, first = k == 1)
      ## beyond two groups the numbers sit right of their bars, with the gap before the bars
      if (n_set > 2 && k > 1)
        cp$bars <- cp$bars + theme(plot.margin = margin(6, 0, 4, CMP_GAP_IN * 72))
      cp
    })
  }

  ## Lays the dots and the counts out in a row of fixed-size panels, as dot_figure() does.
  ## The groups' counts are in the order of the dot columns. With two groups the first has its
  ## numbers left of its bars, mirroring the second.
  strip    <- if (is.null(facet_col)) NULL else
    parent_strip(ds, level, fb$grp, RESERVE$strip)
  assemble <- function(dots, dots_w) {
    cn <- counts_for()
    y_lab_in <- text_w(as.character(fb$grp$axis_lab), BASE_SIZE) + RESERVE$lab_pad
    strip_in <- if (n_strp) strip$width else 0
    num_w    <- vapply(cn, `[[`, 0, "num_w")
    count_w  <- n_set * BAR_W + sum(num_w) + (n_set - 1) * CMP_GAP_IN
    ## at least as wide as the legends side by side
    fig_w <- max(RESERVE$margin + y_lab_in + dots_w + strip_in + RESERVE$gap + count_w, CMP_MIN_FIG_W)

    if (n_set == 2) {
      panels <- list(cn[[1]]$nums, cn[[1]]$bars, cn[[2]]$bars, cn[[2]]$nums)
      widths <- c(dots_w, num_w[1], BAR_W, BAR_W, num_w[2])
    } else {
      panels <- unlist(lapply(cn, function(cp) list(cp$bars, cp$nums)), recursive = FALSE)
      widths <- c(dots_w, as.vector(rbind(BAR_W, num_w)))
    }
    fig <- Reduce(`+`, panels, dots) +
      plot_layout(widths = grid::unit(widths, "in"),
                  heights = grid::unit(panel_h, "in"), guides = "collect") +
      plot_annotation(theme = theme(plot.margin = margin(6, 8, 4, 4))) &
      theme(legend.position = "bottom", legend.box = "horizontal", legend.key = element_blank())
    g <- lay_out(fig)
    list(plot = fig, grob = g, width = fig_w, height = layout_height(g))
  }

  ## the genes' panels: dots (A) or bars (B) in columns, the groups' parents in rows
  facet_genes <- if (is.null(facet_col)) {
    facet_grid(cols = vars(.gene))
  } else {
    facet_grid(rows = vars(.facet), cols = vars(.gene), scales = "free_y", space = "free_y",
               labeller = strip$labeller)
  }
  theme_genes <- theme(
    panel.grid.major = element_line(colour = "grey98"),
    panel.grid.minor = element_blank(),
    panel.spacing.x  = unit(CMP_GENE_GAP, "pt"),
    strip.text.x     = element_text(face = "italic", angle = 90, hjust = 0, vjust = 0.5),
    strip.text.y     = element_text(face = "bold", angle = if (is.null(strip)) 90 else strip$angle,
                                    hjust = if (is.null(strip)) 0.5 else strip$hjust, size = strip_pt),
    plot.margin      = margin(6, 4, 4, 4)
  )

  ## ---- A: paired columns ----
  genes_w <- function(panel_in) n_gene * panel_in + (n_gene - 1) * CMP_GENE_GAP / 72   # all panels
  dots_w  <- genes_w((n_set + 1) * CMP_PITCH_IN)

  ## what colors the dots of A and fills the bars of B, with one scale for both figures
  z_colour <- colour_by == "mean_expr_scaled"
  colour_var <- if (z_colour) "z_joint" else "mean_expr_in_expressing"
  if (z_colour) {
    z_lim <- if (!is.null(clip_at)) clip_at else max(abs(d$z_joint), 1e-6, na.rm = TRUE)
    z_name <- paste0("Mean expression\n(z-score, ", if (n_set == 2) "both" else "all", " groups)")
    colour_scale <- scale_colour_gradient2(
      low = palette[["low"]], mid = palette[["mid"]], high = palette[["high"]], midpoint = 0,
      limits = c(-z_lim, z_lim), oob = scales::squish, name = z_name)
    fill_scale <- scale_fill_gradient2(
      low = palette[["low"]], mid = palette[["mid"]], high = palette[["high"]], midpoint = 0,
      limits = c(-z_lim, z_lim), oob = scales::squish, name = z_name)
  } else {
    ## few numbers: the colorbars here are short, and decimals run into each other
    mean_breaks <- scales::breaks_extended(n = 3)
    colour_scale <- scale_colour_gradient(
      low = palette[["mid"]], high = palette[["high"]], limits = mean_expr_limits(d),
      breaks = mean_breaks, name = MEAN_EXPR_LEGEND)
    fill_scale <- scale_fill_gradient(
      low = palette[["mid"]], high = palette[["high"]], limits = mean_expr_limits(d),
      breaks = mean_breaks, name = MEAN_EXPR_LEGEND)
  }
  dots_A <- ggplot(d, aes(x = subtype, y = .axis)) +
    geom_point(aes(size = pct_expressing, colour = .data[[colour_var]]), na.rm = TRUE) +
    size_scale +
    colour_scale +
    scale_x_discrete(expand = expansion(add = 0.5)) +
    labs(x = NULL, y = NULL) +
    theme_plots() +
    theme_genes +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    guides(size   = guide_legend(order = 1, title.position = "top", nrow = 1),
           colour = guide_colourbar(order = 2, title.position = "top", barwidth = 4, barheight = 0.5)) +
    facet_genes

  fig_a <- assemble(
    dots_A, dots_w)
  if (!bars_too) return(list(a = fig_a, b = NULL))

  ## ---- B: bars about 0 ----
  ## ticks at 0 and at half the track on each side, numbered as fractions of the cells, positive
  ## on both sides: the left side is Non-Basal, not a negative fraction
  x_scale_B <- if (fitted) {
    scale_x_continuous(expand = c(0, 0), breaks = function(lim) c(lim[1] / 2, 0, lim[2] / 2),
                       labels = function(b) format(abs(b) / 100, trim = TRUE, drop0trailing = TRUE))
  } else {
    scale_x_continuous(limits = c(-100, 100), expand = c(0, 0), breaks = c(-50, 0, 50),
                       labels = c("0.5", "0", "0.5"))
  }
  facet_B <- if (is.null(facet_col)) {
    facet_grid(cols = vars(.gene), scales = if (fitted) "free_x" else "fixed")
  } else {
    facet_grid(rows = vars(.facet), cols = vars(.gene), scales = if (fitted) "free" else "free_y",
               space = "free_y")
  }
  ## the x axis title, on two lines where the genes' panels are narrower than it is
  x_title_B <- sprintf("%s (left) and %s (right) proportion", groups[1], groups[2])
  if (text_w(x_title_B, BASE_SIZE) > genes_w(PCT_PANEL_W))
    x_title_B <- sub(" and ", " and\n", x_title_B, fixed = TRUE)
  dots_B <- ggplot(d, aes(y = .axis)) +
    geom_col(aes(x = .track), fill = TRACK_COLOUR, colour = palette[["mid"]], linewidth = 0.3,
             width = 0.8) +                                                    # the track
    geom_col(aes(x = .bar, fill = .data[[colour_var]]), width = 0.8) +   # the % expressing
    geom_vline(xintercept = 0, colour = LINE_COLOUR, linewidth = 0.3) +
    fill_scale +
    x_scale_B +
    labs(x = x_title_B, y = NULL) +
    theme_plots() +
    theme_genes +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = BASE_SIZE - 1)) +
    guides(fill = guide_colourbar(title.position = "top", barwidth = 4, barheight = 0.5)) +
    facet_B

  ## a gene's panel is as wide as a column of the other bar plots (plot_pct_bars.R)
  fig_b <- assemble(
    dots_B, genes_w(PCT_PANEL_W))

  list(a = fig_a, b = fig_b)
}

## plot_pct_bars.R -- the second figure of the Plots tab: the dot plot's information as bars.
##
## The same numbers as the dot plot, laid out differently: groups (cell types, cell states or
## compartments) as rows, one column per gene. In every cell of that grid
##   a beige track runs from 0 to 100% or, with the fitted percent scale, to the gene's highest %,
##   the bar on it is the % of the group's cells expressing the gene,
##   the bar's fill is the mean expression, colored as in the dot plot (see below).
## The rows are in the dot plot's order and carry its labels (names or short codes), and where
## the level has a parent (the compartment of a cell type, the cell type of a cell state) the
## rows are divided by it as in the dot plot: a boxed strip on the right names each parent. To
## the right of each row of columns are the dot plot's cell counts: a narrow barplot and the
## numbers.
##
## The fill follows the Color option, with the dot plot's scales:
##   "mean_expr_in_expressing" the mean expression in the expressing cells (see mean_expr_limits());
##   "mean_expr_scaled"        the z-score of the mean across the groups, blue to beige to rust,
##                             clipped at +/- clip_at (or, with no clip, at the largest |z| shown).

## ---- options ------------------------------------------------------------------
## Width of one gene's column, inches: the same in every bar plot, whatever the dataset, donors,
## level or number of genes (the Basal vs non-Basal bars of plot_compare.R too).
PCT_PANEL_W   <- 0.58
## a gene name wider than this (the column, less a little air) takes the strip text down a point,
## and one that is still wider then has the names written vertically
PCT_NAME_ROOM <- PCT_PANEL_W - 0.02
PCT_MAX_COLS  <- 12                 # genes per row of the figure; more wrap onto further rows
PCT_STRIP_IN  <- 0.30              # room for the gene name above each column
PCT_AXIS_IN   <- 0.20              # room for the axis numbers under each row of columns
PCT_GAP_IN    <- 0.08              # between columns
PCT_FACET_GAP <- 0.06              # between the parent divisions (compartments), and between
                                   # the rows of columns when the genes wrap
PCT_STRIP_W   <- 0.28              # the boxed strip naming each parent, as in the dot plot
PCT_SHORT_BELOW <- 2.4             # a figure shorter than this (few groups, as with the
                                   # compartments) has its colorbar under it, not beside it:
                                   # beside it, the bar would stretch the figure sideways
PCT_MIN_W_BOTTOM <- 3.6            # narrowest figure that holds the colorbar under it, inches

## d: the output of summarise_genes() -- one row per gene x group.
## colour_by, clip_at, labels, dot_scale, palette: as for dot_figure(). dot_scale sets the percent
## axis of the columns:
##   "100p"   every column runs 0-100%, numbered 0, 0.5 and 1 (ticks every 25%);
##   otherwise ("fitted") every column has its own scale, 0 to its gene's highest % rounded up to
##   the next 10% (free x), numbered at half and at the top, in the same fractions, ticks at quarters.
## Returns the plot together with the size in inches it was laid out for.
pct_bar_figure <- function(d, ds, level, colour_by = "mean_expr_scaled", clip_at = NULL,
                           labels = "names", dot_scale = "fitted",
                           palette = palette_colours(NULL)) {
  fitted <- dot_scale != "100p"
  dset <- DATASETS[[ds]]
  spec <- dset$levels[[level]]

  fg    <- figure_groups(d, ds, level, labels)
  d     <- fg$d
  grp   <- fg$grp
  genes <- fg$genes

  ## what fills the bars, and its scale
  if (colour_by == "mean_expr_scaled") {
    z_lim <- if (!is.null(clip_at)) c(-clip_at, clip_at) else
               rep(max(abs(d$mean_expr_scaled), 1e-6), 2) * c(-1, 1)
    fill_scale <- scale_fill_gradient2(
      low = palette[["low"]], mid = palette[["mid"]], high = palette[["high"]], midpoint = 0,
      limits = z_lim, oob = scales::squish, name = "Mean expression\n(z-score)")
  } else {
    fill_scale <- scale_fill_gradient(
      low = palette[["mid"]], high = palette[["high"]], limits = mean_expr_limits(d),
      name = MEAN_EXPR_LEGEND)
  }

  ## where each gene's track ends: 100%, or with a fitted scale the gene's own highest % rounded up
  ## to the next 10%, as the dot plot's fitted scale does for all genes together
  gene_max <- tapply(d$pct_expressing, d$.gene, max)
  gene_max <- setNames(as.numeric(gene_max), names(gene_max))   # a plain named vector, to index by name
  gene_top <- gene_max                                   # (pmax and pmin would drop the names)
  gene_top[] <- if (fitted) pmin(100, pmax(10, ceiling(gene_max / 10) * 10)) else 100
  d$.track <- unname(gene_top[as.character(d$.gene)])

  ## ---- size ----
  n_gene <- length(genes)
  ## genes per row: at most PCT_MAX_COLS, and spread evenly over the rows needed, so that a last
  ## row is short by as little as possible
  n_rows <- ceiling(n_gene / PCT_MAX_COLS)
  n_col  <- ceiling(n_gene / n_rows)
  chunks <- split(genes, ceiling(seq_along(genes) / n_col))   # one row of columns each
  n_grp  <- nrow(grp)
  n_div  <- if (is.null(spec$parent_col)) 1 else nlevels(grp$.facet)   # parent divisions
  strip   <- parent_strip(ds, level, grp, PCT_STRIP_W)
  strip_w <- if (is.null(spec$parent_col)) 0 else strip$width

  ## the cell counts beside every row of columns, as beside the dot plot (see count_panels())
  counts   <- count_panels(grp, spec$parent_col, spacing_y = unit(PCT_FACET_GAP, "in"))

  ## each row of genes has panels of a fixed height (see panel_height()); content_h is what the
  ## rows and the space around them come to, as far as is needed to place the colorbar
  panel_h   <- panel_height(n_grp, n_div, PCT_FACET_GAP)
  content_h <- RESERVE$margin + length(chunks) * (PCT_STRIP_IN + panel_h + PCT_AXIS_IN)
  ## the colorbar goes under a short figure, and beside a tall one (where it has the height)
  bottom <- content_h < PCT_SHORT_BELOW

  ## the gene names, all alike: across the column at the theme's strip size, or a point less where
  ## any of them is wider than the column at that size; where one is still wider, vertically, at the
  ## theme's size again (measured at 10 pt and scaled, as the device takes whole point sizes only)
  name_w   <- text_w(genes, 10, 3) / 10              # inches per point of size
  name_pt  <- 0.8 * BASE_SIZE
  vertical <- name_w * (name_pt - 1) > PCT_NAME_ROOM
  if (!vertical && name_w * name_pt > PCT_NAME_ROOM) name_pt <- name_pt - 1

  ## ---- one plot per row of columns ----
  ## Each row of genes is its own plot, so that the parent divisions can run down every row (a
  ## wrapped facet cannot also be split by rows). A last row with fewer genes is padded with
  ## empty columns, so that its panels are as wide as the others' (fixed panel widths do not do
  ## it: patchwork centers the panels of a shorter row under the longer ones).
  chunk_plot <- function(g) {
    dd <- d[d$.gene %in% g, ]
    pad <- n_col - length(g)
    dd$.gene <- factor(as.character(dd$.gene),
                       levels = c(g, vapply(seq_len(pad), function(i) strrep(" ", i), "")))

    ## ticks every quarter of the column, numbered at 0, half and the top only, as fractions: in
    ## columns this narrow the full set of numbers runs together
    x_scale <- if (fitted) {
      scale_x_continuous(
        expand = c(0, 0),
        breaks = function(lim) lim[2] * c(0, 0.25, 0.5, 0.75, 1),
        ## no number at 0 here: the top of one column would meet the 0 of the next
        labels = function(b) ifelse(seq_along(b) %in% c(3, 5),
                                    format(b / 100, trim = TRUE, drop0trailing = TRUE), ""))
    } else {
      scale_x_continuous(limits = c(0, 100), expand = c(0, 0),
                         breaks = c(0, 25, 50, 75, 100), labels = c("0", "", "0.5", "", "1"))
    }

    p <- ggplot(dd, aes(y = .axis)) +
      ## the track: the full width of the cell, 0-100% or the fitted top
      geom_col(aes(x = .track), fill = TRACK_COLOUR, colour = palette[["mid"]], linewidth = 0.3,
               width = 0.8) +
      ## the bar: % expressing, filled as set above
      geom_col(aes(x = pct_expressing, fill = .data[[colour_by]]), width = 0.8) +
      fill_scale +
      x_scale +
      labs(x = NULL, y = NULL) +
      theme_plots() +
      theme(
        panel.spacing.x  = unit(PCT_GAP_IN, "in"),
        panel.spacing.y  = unit(PCT_FACET_GAP, "in"),
        ## the gene names above the columns, in italics; the parents beside the rows, bold
        ## like the dot plot's strips
        strip.text.x     = element_text(face = "italic", size = name_pt,
                                        angle = if (vertical) 90 else 0,
                                        hjust = if (vertical) 0 else 0.5, vjust = 0.5),
        ## (their size is the theme's default strip size, as in the dot plot)
        strip.text.y     = element_text(face = "bold", angle = strip$angle, hjust = strip$hjust),
        plot.margin      = margin(2, 4, 2, 4)
      )
    ## a fitted scale is free in x, one per gene column
    if (is.null(spec$parent_col)) {
      p + facet_grid(cols = vars(.gene), scales = if (fitted) "free_x" else "fixed", drop = FALSE)
    } else {
      p + facet_grid(rows = vars(.facet), cols = vars(.gene), scales = if (fitted) "free" else "free_y",
                     space = "free_y", drop = FALSE, labeller = strip$labeller)
    }
  }

  ## One layout of three columns, all of fixed width: the genes' panels (so that every gene's
  ## column is PCT_PANEL_W wide), the count bars, the numbers.
  rows <- unlist(lapply(chunks, function(g) list(chunk_plot(g), counts$bars, counts$nums)),
                 recursive = FALSE)
  p <- wrap_plots(rows, ncol = 3, guides = "collect",
                  widths = grid::unit(c(n_col * PCT_PANEL_W + (n_col - 1) * PCT_GAP_IN,
                                        BAR_W, counts$num_w), "in"),
                  heights = grid::unit(rep(panel_h, length(chunks)), "in")) +
    plot_annotation(theme = theme(plot.margin = margin(6, 8, 4, 4))) &
    theme(legend.position = if (bottom) "bottom" else "right",
          legend.margin = margin(2, 2, 2, 2), legend.box.spacing = unit(4, "pt"),
          legend.text = element_text(size = BASE_SIZE - 1), legend.title = element_text(size = BASE_SIZE))
  if (bottom)
    p <- p & guides(fill = guide_colourbar(title.position = "top", barwidth = 5, barheight = 0.5))

  ## as wide as the layout comes to; a colorbar under it needs a least width
  g     <- lay_out(p)
  fig_w <- layout_width(g)
  if (bottom) fig_w <- max(fig_w, PCT_MIN_W_BOTTOM)

  ## the colorbar beside the figure needs its own height
  list(plot = p, grob = g, width = fig_w, height = max(layout_height(g), if (bottom) 0 else 2.4))
}

## plot_dot.R -- the Plots tab: summary table -> dot plot with a cell-count bar panel.
##
## The dot plot is the one from Reed/src/02a, 02b and Yan/src/02a, 02b:
##   groups run down the y axis, genes across the x axis (faceted by the parent level
##   where the level has one), dot size = % of cells expressing, dot color = by the Color
##   option, either the mean expression z-scored across the groups within each gene or the mean
##   in the expressing cells.
## Added here: a bar panel at the far right with the number of cells behind each group,
## written at the end of each bar, so a thin or crowded group can be spotted at a glance.
##
## The figure is sized from its content like the scripts' PDFs, but is not squeezed onto
## A4: on screen it is simply as tall as its rows need, and the downloads match it.

## ---- options ------------------------------------------------------------------
BASE_SIZE <- 9                    # base font size (pt), shared by all the figures
MAX_PLOT_GENES <- 30              # most genes the figures, the table and the download hold

## The look the figures share: theme_bw() at BASE_SIZE, with the lines around the panels and
## around the strips, and the strip text, in LINE_COLOUR (no darker), and white strips.
LINE_COLOUR <- "gray40"
## the track behind the % bars: filled white, and outlined in the palette's mid color where it is
## drawn (a bar near z = 0 is filled with that same mid color, so a mid fill would hide it)
TRACK_COLOUR <- "white"
theme_plots <- function() {
  theme_bw(base_size = BASE_SIZE) +
    theme(
      panel.border     = element_rect(fill = NA, colour = LINE_COLOUR),
      axis.ticks       = element_line(colour = LINE_COLOUR),
      strip.background = element_rect(fill = "white", colour = LINE_COLOUR),
      strip.text       = element_text(colour = LINE_COLOUR)
    )
}

## Size per unit of content: the figure grows by COL_IN for every gene and by ROW_IN for
## every row. ROW_IN is the height of a group on the y axis in every figure and at every level
## (the dot plot, the bars per gene and the Basal vs non-Basal figures), so a group is as tall
## in one as in another.
COL_IN         <- 0.15            # width added per gene
ROW_IN         <- 0.15            # height added per group, in every figure

## The panels of every figure have a fixed height in inches, so that a group is ROW_IN tall
## whatever else is in the figure. A discrete axis is drawn 0.6 of a row beyond its first and last
## group, so a panel of n groups spans n + 0.2 rows; the parent facets of a level share their
## panel area in proportion to that, and are `gap_in` apart. The height of the figure is then what
## its panels and everything around them (labels, strips, legends, titles) add up to.
FACET_GAP_IN <- (BASE_SIZE / 2) / 72.27     # panel.spacing of the plots, which is half the base size
panel_height <- function(n_row, n_facets, gap_in = FACET_GAP_IN) {
  n_facets <- max(n_facets, 1)
  ROW_IN * (n_row + 0.2 * n_facets) + (n_facets - 1) * gap_in
}

## Laying a figure out (every panel is built) is the slow part, so each figure is laid out once:
## its size is read from that layout (`g`, a gtable), and the screen draws the same one.
## Parts of a layout are sized with the fonts of the device that is open while it is made, so it is
## made on the kind of device Shiny draws the screen with (ragg where installed, else png()).
lay_out <- function(p) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_capture(res = PLOT_RES)
  } else {
    file <- tempfile(fileext = ".png")
    on.exit(unlink(file), add = TRUE)
    grDevices::png(file, res = PLOT_RES)
  }
  dev <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(dev), add = TRUE, after = FALSE)
  patchwork::patchworkGrob(p)
}

## the height and width in inches of a layout whose panel sizes are all fixed
layout_height <- function(g) on_null_device(sum(grid::convertHeight(g$heights, "in", valueOnly = TRUE)))
layout_width  <- function(g) on_null_device(sum(grid::convertWidth(g$widths, "in", valueOnly = TRUE)))

## draws a figure, list(plot, grob, width, height), from its layout, on the open device
draw_figure <- function(f) {
  grid::grid.newpage()
  grid::grid.draw(f$grob)
}

BAR_W <- 0.675                    # width of the bar panel, inches; the numbers sit outside it
NUM_GAP <- 0.05                   # between the bar panel and the numbers beside it, inches

## Fixed space the panel cannot use. Deliberately generous: better a slightly roomy
## margin than labels running under the panel.
RESERVE <- list(
  margin   = 0.30,                # plot margins, both dimensions
  strip    = 0.28,                # facet strip beside the dots
  gap      = 0.10,                # between the dot panel's strip and the bars
  lab_pad  = 0.16                 # tick marks and gap
)
## The legends always sit under the plot, so that a plot with few genes is not stretched
## sideways by a column of legends: size on the left, color on the right. They are centered under
## the panels, which the group names push to the right, so a figure is widened where needed to
## the width of the legends plus that of the names: see legend_w().

## The choices of the percent scale, which the dot plot and the bars-per-gene plot share (the
## `dot_scale` argument of both). Plain ASCII: selectInput() cannot carry an en dash in a label
## when R runs in a C locale, and shows it as <U+2013>.
PERCENT_SCALE_CHOICES <- c("Fitted to the data" = "fitted", "Always 0-100%" = "100p")

## ---- the "Mean expression" color ----------------------------------------------
## The Color option "Mean expression" is the same in every figure: the mean over the expressing
## cells only (`mean_expr_in_expressing`), from the palette's mid color at 0 to its high color at
## the highest mean among the groups drawn that express a gene. Starting at 0 keeps even the
## lowest mean a little darker than the beige it comes from.
MEAN_EXPR_LEGEND <- "Mean expression\nin expressing cells"
mean_expr_limits <- function(d) {
  shown <- d$mean_expr_in_expressing[which(d$n_expressing > 0)]
  c(0, if (length(shown)) max(shown) else 1)
}

## ---- measuring text -----------------------------------------------------------
## Measure text rather than guessing from character counts: a label that overruns its room is
## silently clipped by the device. Base graphics need an open device, so every
## measurement runs on an explicit null one.
on_null_device <- function(expr) {
  pdf(file = NULL, width = 50, height = 50)
  on.exit(invisible(dev.off()), add = TRUE)
  force(expr)
}

text_w <- function(s, pt, face = 1) {
  if (!length(s)) return(0)
  on_null_device({
    par(ps = pt, font = face)
    max(strwidth(s, units = "inches"))
  })
}

## the width in inches of the collected legends of a layout (see lay_out())
legend_w <- function(g) {
  on_null_device({
    boxes <- Filter(function(b) inherits(b, "gtable"), g$grobs[grep("guide-box", g$layout$name)])
    sum(vapply(boxes, function(b) sum(grid::convertWidth(b$widths, "in", valueOnly = TRUE)), 0))
  })
}

## ---- the strips naming the parents ---------------------------------------------
## The strips of every figure; their text runs down it. Where the dataset sets `strip_codes`
## (Chen: long names do not fit a facet of few rows), a parent is named by its short code, and a
## parent that is its own only group (the pooled Epithelial) is left blank. `grp` is
## figure_groups()'s, `vertical_w` the room the strip takes. Returns that width in inches, the
## angle and hjust of the text, and facet_grid()'s `labeller`.
parent_strip <- function(ds, level, grp, vertical_w) {
  dset  <- DATASETS[[ds]]
  spec  <- dset$levels[[level]]
  strip <- list(width = vertical_w, angle = 90, hjust = 0.5, labeller = "label_value")
  if (!isTRUE(dset$strip_codes) || is.null(spec$parent_col)) return(strip)
  shown <- levels(grp$.facet)
  first <- grp[match(shown, grp$.facet), ]                      # one row per parent
  ids   <- first[[spec$parent_col]]
  alone <- as.vector(table(grp$.facet)[shown]) == 1 &
    group_labels(ds, spec$group_col, first[[spec$group_col]]) == group_labels(ds, spec$parent_col, ids)
  text  <- ifelse(alone, "", group_labels(ds, spec$parent_col, ids, "codes"))
  strip$labeller <- labeller(.facet = setNames(text, shown))
  strip
}

## ---- groups and genes, as every figure lays them out ---------------------------
## Puts the groups of one level in the order they run down (or across) a figure, with the
## display labels of the chosen mode, and labels the genes. Shared by the dot plot and the
## bar plot, so the same group reads the same, and in the same place, in both.
##
## Adds to `d`: .axis (the group's label, as a factor, first group last), .facet (the parent
## level's label, where the level has one) and .gene (the gene's label, as a factor).
## Returns list(d, grp, genes): `grp` is one row per group in figure order, with n_cells,
## axis_lab (a factor, first group last) and .facet; `genes` the gene labels in the order
## they were asked for.
figure_groups <- function(d, ds, level, labels = "names") {
  dset <- DATASETS[[ds]]
  spec <- dset$levels[[level]]
  axis_col  <- spec$group_col
  facet_col <- spec$parent_col

  axis_lab  <- function(x) group_labels(ds, axis_col, x, labels)
  facet_lab <- function(x) group_labels(ds, facet_col, x, labels)

  ## the groups, one row each, in the order they run down the figure
  grp <- d[!duplicated(d[[axis_col]]), c(facet_col, axis_col, "n_cells")]
  if (!is.null(facet_col)) {
    f_lvls <- c(spec$facet_order[spec$facet_order %in% grp[[facet_col]]],
                sort(setdiff(unique(grp[[facet_col]]), spec$facet_order)))
    ## within a facet: the level's own order where it has one, the rest alphabetically
    grp <- grp[order(match(grp[[facet_col]], f_lvls), match(grp[[axis_col]], spec$group_order),
                     grp[[axis_col]]), ]
  }
  grp$axis_lab <- axis_lab(grp[[axis_col]])
  ## two groups with the same display name would look like one group but be drawn as two
  if (anyDuplicated(grp$axis_lab))
    stop("Two groups end up with the same display name: ",
         paste(unique(grp$axis_lab[duplicated(grp$axis_lab)]), collapse = ", "))
  grp$axis_lab <- factor(grp$axis_lab, levels = rev(grp$axis_lab))   # first group on top
  if (!is.null(facet_col))
    grp$.facet <- factor(facet_lab(grp[[facet_col]]), levels = unique(facet_lab(grp[[facet_col]])))

  d$.axis <- factor(axis_lab(d[[axis_col]]), levels = levels(grp$axis_lab))
  if (!is.null(facet_col)) d$.facet <- factor(facet_lab(d[[facet_col]]), levels = levels(grp$.facet))

  ## a symbol that maps to several Ensembl IDs is drawn once per ID, labeled by it
  n_ids   <- tapply(d$ensembl_id, d$symbol, function(x) length(unique(x)))
  label   <- ifelse(n_ids[d$symbol] > 1, paste0(d$symbol, " (", d$ensembl_id, ")"), d$symbol)
  genes   <- unique(label)
  d$.gene <- factor(label, levels = genes)

  list(d = d, grp = grp, genes = genes)
}

## ---- the cell counts beside a figure -------------------------------------------
## A narrow barplot of the number of cells behind each group, and beside it a column with the
## numbers themselves, left-aligned just past the bars. The longest bar fills its panel. Both are
## drawn with the same rows and facets as the figure they go with, so that every bar and number
## lines up with its row; `spacing_y` is that figure's gap between facets, which they must share
## or the rows would drift apart. `grp` is one row per group, as figure_groups() returns it.
## Returns the two plots and the width in inches of the numbers' column (the bars' is BAR_W).
count_panels <- function(grp, facet_col, spacing_y = unit(BASE_SIZE / 2, "pt")) {
  labels <- format(grp$n_cells, big.mark = ",", trim = TRUE)
  ## the width of the longest number, a gap before it (so the numbers start close to the bars)
  ## and a little room after
  num_w <- NUM_GAP + text_w(labels, BASE_SIZE - 1) + 0.04

  bars <- ggplot(grp, aes(y = axis_lab, x = n_cells)) +
    geom_col(fill = "grey70", width = 0.7) +
    scale_x_continuous(limits = c(0, max(grp$n_cells)), expand = c(0, 0)) +
    labs(x = "Cells", y = NULL) +
    theme_plots() +
    theme(
      axis.text.x = element_blank(), axis.ticks.x = element_blank(),
      axis.text.y = element_blank(), axis.ticks.y = element_blank(),
      panel.grid  = element_blank(),
      panel.spacing.y = spacing_y,
      strip.text  = element_blank(), strip.background = element_blank(),
      plot.margin = margin(6, 0, 4, 0)
    )
  nums <- ggplot(grp, aes(y = axis_lab)) +
    geom_text(aes(x = NUM_GAP / num_w, label = labels),
              hjust = 0, size = (BASE_SIZE - 1) / ggplot2::.pt) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    theme_void(base_size = BASE_SIZE) +
    theme(panel.spacing = spacing_y, strip.text = element_blank(),
          plot.margin = margin(6, 0, 4, 0))
  if (!is.null(facet_col)) {
    bars <- bars + facet_grid(rows = vars(.facet), scales = "free_y", space = "free_y")
    nums <- nums + facet_grid(rows = vars(.facet), scales = "free_y", space = "free_y")
  }
  list(bars = bars, nums = nums, num_w = num_w)
}

## ---- the figure ---------------------------------------------------------------
## d: the output of summarise_genes() -- one row per gene x group.
## clip_at: z-scores beyond +/- this share the end color; NULL sets the limits to the
##   observed maximum |z|, symmetrically about 0 (nothing squished).
## labels: "names" shows the cell table's names, "codes" its short codes (cell states and
##   cell types; compartments are always named).
## palette: the three colors of the chosen palette (see palettes.R).
## Returns the plot together with the size in inches it was laid out for.
dot_figure <- function(d, ds, level, colour_by = "mean_expr_scaled",
                       clip_at = NULL, dot_scale = "fitted", labels = "names",
                       palette = palette_colours(NULL)) {
  dset <- DATASETS[[ds]]
  spec <- dset$levels[[level]]
  axis_col  <- spec$group_col
  facet_col <- spec$parent_col

  fg    <- figure_groups(d, ds, level, labels)
  d     <- fg$d
  grp   <- fg$grp
  genes <- fg$genes

  ## ---- size ----
  n_gene <- length(genes)
  n_row  <- nrow(grp)
  n_strp <- if (is.null(facet_col)) 0 else nlevels(d$.facet)
  row_in <- ROW_IN

  y_lab_in <- text_w(as.character(grp$axis_lab), BASE_SIZE) + RESERVE$lab_pad
  strip    <- parent_strip(ds, level, grp, RESERVE$strip)
  strip_in <- if (n_strp) strip$width else 0
  dots_w   <- n_gene * COL_IN

  counts    <- count_panels(grp, facet_col)
  num_w     <- counts$num_w
  content_w <- RESERVE$margin + y_lab_in + dots_w + strip_in + RESERVE$gap + BAR_W + num_w

  ## dots must not collide: cap their diameter at the tighter of the two pitches
  dot_max <- max(1.2, min(6, min(COL_IN, row_in) * 25.4 * 0.80))
  dot_rng <- c(min(0.35, dot_max / 8), dot_max)

  ## ---- dot-size scale ----
  ## Either always 0-100%, or fitted: the observed maximum rounded up to the next 10%. The
  ## step is chosen so the top of the scale is always itself a break -- otherwise the
  ## legend can stop at 60 on a scale that runs to 70, which reads as a wrong axis.
  if (dot_scale == "100p") {
    size_lim <- 100
    size_brk <- c(0, 25, 50, 75, 100)
  } else {
    size_lim <- min(100, max(10, ceiling(max(d$pct_expressing, 0) / 10) * 10))
    step     <- if (size_lim <= 50 || size_lim %% 20 != 0) 10 else 20
    if (size_lim <= 20) step <- 5
    size_brk <- seq(0, size_lim, by = step)
  }

  ## ---- color scale ----
  colour_scale <- if (colour_by == "mean_expr_scaled") {
    lim <- if (!is.null(clip_at)) c(-clip_at, clip_at) else
             rep(max(abs(d$mean_expr_scaled), 1e-6), 2) * c(-1, 1)
    scale_colour_gradient2(low = palette[["low"]], mid = palette[["mid"]], high = palette[["high"]], midpoint = 0,
                           name = "Mean expression\n(z-score)", limits = lim, oob = scales::squish)
  } else {
    ## not scaled, so no negative side: from the palette's center color up
    scale_colour_gradient(low = palette[["mid"]], high = palette[["high"]],
                          limits = mean_expr_limits(d), name = MEAN_EXPR_LEGEND)
  }

  ## ---- dots ----
  dots <- ggplot(d, aes(x = .gene, y = .axis)) +
    geom_point(aes(size = pct_expressing, colour = .data[[colour_by]])) +
    scale_size_continuous(range = dot_rng, limits = c(0, size_lim), breaks = size_brk,
                          name = "% expressing cells") +
    colour_scale +
    scale_x_discrete(drop = FALSE) +
    labs(x = NULL, y = NULL) +
    theme_plots() +
    theme(
      axis.text.x      = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
      panel.grid.major = element_line(colour = "grey98"),
      panel.grid.minor = element_blank(),
      strip.text.y     = element_text(face = "bold", angle = strip$angle, hjust = strip$hjust),
      plot.margin      = margin(6, 4, 4, 4)
    ) +
    guides(
      size   = guide_legend(order = 1, title.position = "top", nrow = 1),
      colour = guide_colourbar(order = 2, title.position = "top", barwidth = 5, barheight = 0.5))
  if (!is.null(facet_col))
    dots <- dots + facet_grid(rows = vars(.facet), scales = "free_y", space = "free_y",
                              labeller = strip$labeller)

  fig <- (dots + counts$bars + counts$nums) +
    plot_layout(widths = grid::unit(c(dots_w, BAR_W, num_w), "in"),
                heights = grid::unit(panel_height(n_row, n_strp), "in"), guides = "collect") +
    plot_annotation(theme = theme(plot.margin = margin(6, 8, 4, 4))) &
    theme(
      legend.position = "bottom",
      legend.box      = "horizontal",
      legend.key      = element_blank(),
      ## compact, so that the legends cost as little height as they can
      legend.key.spacing.x = unit(2, "pt"),
      legend.key.spacing.y = unit(0, "pt"),
      legend.spacing.y     = unit(2, "pt"),
      legend.box.spacing   = unit(4, "pt"),
      legend.margin        = margin(2, 2, 2, 2),
      legend.text          = element_text(size = BASE_SIZE - 1),
      legend.title         = element_text(size = BASE_SIZE)
    )

  g     <- lay_out(fig)
  fig_w <- max(content_w, y_lab_in + legend_w(g) + RESERVE$margin)

  list(plot = fig, grob = g, width = fig_w, height = layout_height(g))
}

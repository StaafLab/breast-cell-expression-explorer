## table_gt.R -- the Table tab: summary data frame -> gt table.
##
## Shown: the columns a reader scans for (gene, compartment, group and its short code, size,
## % expressing, the two means and the z-score). The download carries these and the rest of
## `summarise_genes()`'s columns, including n_expressing, sd_expr and ensembl_id.
## `d` is expected to have been through label_table(), as the download is.

summary_gt <- function(d, ds, level) {
  spec <- DATASETS[[ds]]$levels[[level]]
  ## the columns naming the group, coarsest first, as far as the level has them
  headers <- c(compartment_name = "Compartment", cell_type_name = "Cell type",
               cell_state_name = "Cell state", setNames("Code", paste0(level, "_code")))
  group_cols <- intersect(names(headers), names(d))
  code_col   <- intersect(paste0(level, "_code"), group_cols)

  ## the donor group, where the table holds more than one (Basal vs non-Basal)
  donor_col <- if ("donor_group" %in% names(d)) "donor_group"

  cols <- c("symbol", donor_col, group_cols, spec$count_col, "n_cells",
            "pct_expressing", "mean_expr", "mean_expr_in_expressing", "mean_expr_scaled")
  labels <- c(
    symbol = "Gene",
    setNames("Donor group",               donor_col),
    headers[group_cols],
    setNames(spec$count_label,            spec$count_col),
    n_cells = "Cells",
    pct_expressing = "% expressing",
    mean_expr = "Mean expression",
    mean_expr_in_expressing = "Mean, expressing cells",
    mean_expr_scaled = "z-score"
  )

  ## built as formulas by hand: cols_width() evaluates its left-hand sides against the
  ## table's columns only, so a local variable such as `spec` is not visible there
  ## label columns are sized to their longest entry (about 7 px a character), numbers to
  ## fit the two-word headers without breaking inside a word
  fit  <- function(col, lo, hi) min(hi, max(lo, 7 * max(nchar(d[[col]])) + 24))
  text_cols <- c("symbol", donor_col, group_cols)
  ## the code column takes some of the room, so long names wrap a little sooner
  widest <- if (length(code_col)) 200 else 280
  group_w <- vapply(group_cols, function(col)
    if (col %in% code_col) fit(col, 75, 110)
    else if (col == "compartment_name") fit(col, 110, 140)
    else fit(col, 110, widest), 0)
  px_w <- c(setNames(80, "symbol"),
            if (!is.null(donor_col)) setNames(95, donor_col),
            group_w,
            setNames(rep(105, length(cols) - length(text_cols)), setdiff(cols, text_cols)))
  ## the short columns (counts, z-score) do not need the room the others do
  px_w[names(px_w) %in% c("n_cells", "n_donors", "n_states", "n_cell_types", "mean_expr_scaled")] <- 85
  widths <- lapply(names(px_w), function(n) as.formula(sprintf("`%s` ~ px(%d)", n, px_w[[n]])))

  tab <- gt(d[cols]) |>
    cols_label(.list = as.list(labels)) |>
    fmt_integer(columns = any_of(c("n_cells", spec$count_col))) |>
    fmt_number(columns = "pct_expressing", decimals = 1) |>
    fmt_number(columns = c("mean_expr", "mean_expr_in_expressing"), decimals = 3) |>
    fmt_number(columns = "mean_expr_scaled", decimals = 2) |>
    cols_align("right", columns = -any_of(text_cols)) |>
    ## the ontology labels are long; without room they wrap into rows several lines tall
    cols_width(.list = widths) |>
    ## two points below the browser default of 12 pt (16 px), i.e. 10 pt = 13.33 px; the
    ## table only, the rest of the app keeps its size
    tab_options(table.font.size = px(40 / 3)) |>
    opt_interactive(
      use_search = TRUE, use_filters = TRUE, use_compact_mode = TRUE,
      use_page_size_select = TRUE, page_size_values = c(10, 25, 50, 100),
      page_size_default = 25
    )
  ## a group without cells (a comparison of subgroups) shows dashes for its values
  if (anyNA(d[cols])) tab <- sub_missing(tab, missing_text = "\u2013")
  tab
}

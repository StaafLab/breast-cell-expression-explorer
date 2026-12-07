## methods_ui.R -- the text of the Data & methods tab, and the cards above the plots.
##
## The wording follows each dataset's METHODS.md. Only `selection_note()` depends on the
## grouping level; the rest changes with the dataset alone.

## The app's name, in the title bar and in the footnote of the PDF
APP_NAME <- "Breast Cell Expression Explorer"

## The publication of this app, shown under the title and in "Citation and data source".
## Placeholder: once it is out, fill in the text and set the URL, which makes it a link.
APP_PAPER     <- "Nacer et al. (2027) TO BE ADDED"
APP_PAPER_URL <- NULL

app_citation <- function() {
  if (is.null(APP_PAPER_URL)) return(APP_PAPER)
  tags$a(href = APP_PAPER_URL, target = "_blank", rel = "noopener", APP_PAPER)
}

## The largest z-score attainable over n groups is (n - 1) / sqrt(n): one group stands
## alone and the other n - 1 sit at the same level.
z_ceiling <- function(n) (n - 1) / sqrt(n)

## The line that follows the current selection. For Yan and Chen the donor group sets how many
## donors stand behind every number; a handful of donors gets an explicit warning.
selection_note <- function(ds, level, donors = NULL) {
  d    <- DATASETS[[ds]]
  n    <- d$levels[[level]]$n
  noun <- d$level_noun[[level]]
  ceil <- format(round(z_ceiling(n), 2), nsmall = 2)
  ## what one row of the data is, for the warning about few donors
  unit <- c(cell_state = "state", cell_type = "cell type", compartment = "compartment")[[level]]

  if (is.null(d$donor_sets)) {
    return(tags$p(
      sprintf("z-scores run over %d %s, so the largest attainable value is %s.", n, noun, ceil)
    ))
  }

  if (identical(donors, "compare")) {
    sets <- view_sets(ds, donors)
    few  <- Filter(function(s) s$n <= 15, sets)
    return(tags$p(
      sprintf("%s, each summarized on its own over up to %d %s.",
              and_list(vapply(sets, function(s) sprintf("%s (%d donors)", s$label, s$n), "")), n, noun),
      lapply(few, function(s) tags$span(
        sprintf(" With only %d %s donors, per-%s means are weakly supported – interpret with care.",
                s$n, s$label, unit)))
    ))
  }

  set <- d$donor_sets[[d$donor_views[[donors]]$sets]]
  tags$p(
    sprintf("%s: %d donors. z-scores run over up to %d %s%s; the largest attainable value is %s.",
            set$label, set$n, n, noun,
            if (level == "cell_state")
              " (states no chosen donor contributes to are dropped, which lowers the ceiling)"
            else "",
            ceil),
    if (set$n <= 15)
      tags$span(sprintf(" With only %d donors, per-%s means are weakly supported – interpret with care.",
                        set$n, unit))
  )
}

how_to_read <- function() {
  tags$ul(
    tags$li(tags$strong("Dot size"), " is the percentage of cells in the group with nonzero counts (deemed expressing)."),
    tags$li(tags$strong("Dot color"), " is, by default, the mean log-normalized expression of the group, z-scored across all groups within each gene. By default the color scale is clipped at ±2 s.d. when the groups are the finest level (cell types in the Reed atlas, cell states in Yan and Chen) and not clipped at the coarser levels; under Color scale the clip can be switched on or off and its limit changed."),
    tags$li("The percent scale of the dot plot and of the bar plot is either fitted to the data or always 0–100% (0-1). Fitted, the dot plot's dot-size scale or the bar plot's x axis scale runs to just above the highest % observed."),
    tags$li("There are two Color options, for the dots and the bars alike: the z-scored mean or Mean expression (which is taken over the expressing cells only)."),
    tags$li("In the Bar plot tab, we see the same numbers in a bar plot instead to more easily compare proportions."),
    tags$li(tags$strong("Gray bars"), " on the right give the number of cells behind each group. Every gene uses the same cells, so the bars do not depend on the genes chosen.")
  )
}

## What the figures of a comparison view show; replaces how_to_read() there
how_to_read_compare <- function(ds) {
  if (ds == "chen") return(tags$ul(
    tags$li(tags$strong("The figure."), " Each gene has three columns, ER+, HER2+ and TNBC. Dot size is the percentage of cells expressing that gene. By default, dot color is the mean log-normalized expression, z-scored per gene across all three donor groups together, so a gene that is higher in one group is redder there. This differs from the Table, whose z-scores run within each donor group."),
    tags$li(tags$strong("Color."), " The Mean expression option colors by the mean over the expressing cells only, on one scale for all genes and donor groups."),
    tags$li(tags$strong("No dot"), " means that the donor group has no cells of that kind: its count is 0."),
    tags$li(tags$strong("Cell counts"), " of the three groups sit on the right, on one scale; a count below 20 cells is red and bold, as the percentages behind it are noisy.")
  ))
  tags$ul(
    tags$li(tags$strong("Dot plot."), " Each gene has two columns, Non-Basal and Basal. Dot size is the percentage of cells expressing that gene. By default, dot color is the mean log-normalized expression, z-scored per gene across both donor groups together. This differs from the Table with z-scores that run within each donor group. Alternative color option is Mean expression (mean over the expressing cells only) on one scale for all genes and donor groups."),
    tags$li(tags$strong("Bar plot."), " One panel per gene, as the bars of the All donors view but centered on 0: each group has a bar of the percentage of its cells expressing the gene, to the right for Basal and to the left for Non-Basal. The bar is colored as chosen by the user (z-score or mean expression). With the fitted percent scale every gene has a scale of its own, just above its highest percentage in either donor group; with the 0\u2013100% (0-1) scale all genes share one."),
    tags$li(tags$strong("Cell counts"), " of Non-Basal and of Basal tumors sit on the right of both figures; a count below 20 cells is red and bold, as the percentages behind it are noisy.")
  )
}

zscore_notes <- function() {
  tags$ul(
    tags$li("Each group counts once, whatever its size. The z-score is taken over the group means, not over cells."),
    tags$li("It is relative within one gene, never a level. A gene averaging 0.01 everywhere and 0.02 in one group still scores strongly positive; absolute abundance is carried by dot size."),
    tags$li("Every gene is forced to mean 0 and s.d. 1 across the groups, so color contrast within a flat gene is not evidence of enrichment."),
    tags$li("The scale is bounded, and shrinks with the number of groups. Coarser groupings are recomputed from the coarser means, not averaged from the finer z-scores, and by default their color scale is not clipped. Over 3 compartments the largest attainable value is 1.15, so a ±2 clip could never engage there.")
  )
}

## The cell table as a nested list: compartments, their cell types and, where the dataset has
## them, the cell states of each type. A cell type or state reads "Name (code)", or the name alone
## where the code is the same. Levels that only repeat the name of the group above them (Chen's
## pooled epithelium) are not listed again.
cell_grouping <- function(ds) {
  nest <- function(cells, levels) {
    level <- levels[1]
    tags$ul(lapply(unique(cells[[level]]), function(id) {
      rows <- cells[cells[[level]] == id, ]
      name <- rows[[paste0(level, "_name")]][1]
      below <- levels[-1]
      if (length(below) && all(unlist(rows[paste0(below, "_name")]) == name)) below <- character()
      item <- if (level == "compartment") tags$strong(paste0(name, if (length(below)) ":")) else {
        code <- rows[[paste0(level, "_code")]][1]
        if (code == name) name else sprintf("%s (%s)", name, code)
      }
      tags$li(item, if (length(below)) nest(rows, below))
    }))
  }
  ## the dataset's levels are listed finest first
  nest(DATASETS[[ds]]$cells, rev(names(DATASETS[[ds]]$levels)))
}

dataset_notes <- function(ds) {
  switch(ds,
    chen = tags$ul(
      tags$li(tags$strong("HER2+ includes ER+ tumors."), " Each donor has one subgroup: HER2+ whatever the ER status, ER+ (HER2 negative or not reported), or TNBC. At least 6 of the 22 HER2+ donors are also ER+."),
      tags$li("The subgroups were collected by hand from the source publications, the atlas authors' code, or from the ", tags$code("disease"), " field of the atlas file. For the 14 Qian donors, the published patient table was matched to the atlas's donor ids by order and age decade, as no published file links the two."),
      tags$li("Cell types and compartments are groupings of the atlas's cell state labels made for this app; they are not columns of the atlas file."),
      tags$li("The atlas's 17 epithelial clusters (", tags$code("epi_*"), ") are shown combined as one cell state, Epithelial. They contain ", tags$strong("both malignant and non-malignant"), " epithelial cells as we did not have malignancy information per cell."),
      tags$li("The atlas pools eight studies with different 10x chemistries, and the subgroups are not balanced across them."),
      tags$li("When comparing donor groups: while z-scores on Plots are calculated per gene across all three donor groups together, z-scores on the Table run within each donor group.")
    ),
    reed = NULL,
    yan = tags$ul(
      tags$li("Cell states differ greatly in how many donors contribute to them, it could be as little as 12 donors. This means a per-state mean is not uniformly well supported. The ", tags$code("n_donors"), " column of the Table tab carries this information."),
      tags$li("The three compartments are sums of the cell types. The atlas holds no normal epithelium, so the epithelial compartment is cancer cells only."),
      tags$li("When comparing donor groups: while z-scores on Plots are calculated per gene across both Basal/non-Basal donor groups together, z-scores on the Table run within each donor group.")
      )
  )
}

detailed_methods <- function(ds) {
  switch(ds,
    chen = tags$p(
      "Processed single-cell RNA-seq data were obtained from the CZ CELLxGENE Discover collection as a single ",
      tags$code(".h5ad"), " file with 621,200 cells and 37,389 features from 138 donors integrated from eight published studies. Analyses used the log-normalized expression matrix in ",
      tags$code("X"), " (Seurat LogNormalize). Cells were grouped by the authors' ", tags$code("author_cell_type"),
      " annotation (62 labels). Cells of the generic label ", tags$code("Prolif Stromal"), " (proliferating stromal cells, 581 cells) were excluded, and the 17 epithelial cluster labels (", tags$code("epi_*"), ") were pooled into one, leaving 45 cell states. Each donor was assigned a clinical subgroup (ER+, HER2+ or TNBC). Four donors (BB184, TBB338, gao-DCIS1, pal-Patient 0114) did not have a clear subgroup and were removed, and so we retained 134 donors and 588,985 cells. ",
      "For every gene, donor and cell state the sum of expression, the sum of squared expression, and the number of expressing cells (nonzero counts) were recorded. A subgroup is the sum of these quantities over its donors. ",
            "Cell types and compartments are sums of appropriate cell states, and z-scores are recomputed over their means."
    ),
    reed = tags$p(
      "Processed single-cell RNA-seq data were obtained from the CZ CELLxGENE Discover collection as three ",
      tags$code(".h5ad"), " files for the epithelial, stromal and immune compartments, sharing an identical 33,604 feature space created from 55 donors. Analyses used the log-normalized expression matrix in ",
      tags$code("X"), " (Scanpy lognorm). Doublets and stripped nuclei (19,093 cells) and cells of the generic type ", tags$code("mammary gland epithelial cell"), " (966 cells) were excluded, retaining 774,644 of 794,703 cells (342,595 epithelial, 407,829 stromal, 24,220 immune) across 24 cell types. ",
      "The data were summarized in a single pass: for every gene and cell type, the sum of expression, the sum of squared expression, and the number of expressing cells (nonzero counts) were recorded. From these quantities, the mean and standard deviation across all cells of that particular type (zeros included), the mean across expressing cells only, and the percentage of expressing cells were derived."
    ),
    yan = tags$p(
      "Processed single-cell RNA-seq data were obtained from the CZ CELLxGENE Discover collection as a single ",
      tags$code(".h5ad"), " file with 427,823 cells and 32,354 features from 101 patients. Analyses used the log-normalized matrix in ",
      tags$code("X"), " (Scanpy lognorm). Cells were grouped by the authors' ", tags$code("cell_state"),
      " annotation; a few label names were repaired (such as ", tags$code("plasma-lgA"), " to ", tags$code("plasma-IgA"),
      ", double underscores collapsed), and 357 cells with an",
      tags$code("Unresolved"), " metaprogram were excluded, leaving 427,466 cells in 60 states. ",
      "The data were summarized in a single pass: for every gene and cell state, the sum of expression, sum of squared expression, and the number of expressing cells (nonzero counts) were recorded. Two donor subsets are also available (80 Basal and 10 non-Basal tumors); they were classified through clustering tumor-cell pseudobulk expression as described in the original publication related to this app."
    )
  )
}

methods_ui <- function(ds) {
  d <- DATASETS[[ds]]
  tagList(
    tags$h4(d$title),
    tags$p(d$cells_line),
    ## every section is a card across the width of the tab, all of it always shown
    card(
      card_header("Citations and data source"),
      card_body(
        tags$p("Original data publication: ", tags$a(href = d$doi, target = "_blank", rel = "noopener", d$paper)),
        tags$p("Data set: ", tags$a(href = d$collection, target = "_blank", rel = "noopener", "CZ CELLxGENE Discover collection"),
               sprintf(" (%s)", d$data_version)),
        tags$p("App publication: ", app_citation())
      )
    ),
    card(card_header("Data processing"), card_body(detailed_methods(ds))),
    card(
      card_header("Cell grouping"),
      card_body(
        cell_grouping(ds),
        tags$p("We attempted to standardize cell state/type names and codes for this app, so they may differ from the annotation's own labels.")
      )
    ),
    card(
      card_header("Do note"),
      card_body(
        dataset_notes(ds),
        tags$p(tags$strong("Interpreting the z-score")),
        zscore_notes()
      )
    )
  )
}

## The card at the top of the Plots tab: what the figures of the current view show. It is a
## <details> element, so it starts closed and a click on its header opens it.
plot_help_ui <- function(ds, donors = NULL) {
  tags$details(
    class = "card plot-help",
    tags$summary(class = "card-header", "What the plot shows"),
    div(class = "card-body",
        if (identical(donors, "compare")) how_to_read_compare(ds) else how_to_read())
  )
}

## The card under it, always open
current_selection_ui <- function(ds, level, donors = NULL) {
  card(card_header("Current selection"), card_body(selection_note(ds, level, donors)))
}

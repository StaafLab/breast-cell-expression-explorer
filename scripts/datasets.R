## datasets.R -- what the app knows about each dataset, apart from the expression data.
##
## Everything the sidebar and the Data & methods tab need to adapt to the chosen dataset
## lives here, so adding a dataset means adding one entry. The cube files themselves are
## not touched yet; the numbers below are the ones given in each dataset's METHODS.md.

## The cell groups themselves (which cell type and compartment each belongs to, their names,
## codes and order) are not here: they are in tables/<dataset>_cells.tsv, see cell_tables.R.
## with_cell_table() below fills them into each entry, as `cells`, `labels` and the
## levels' `n`, `has_codes` and orders. `cells_line` holds a %d for the number of groups of each
## level, finest first.

DATASETS <- list(
  reed = list(
    label      = "Normal breast cell atlas (Reed)",
    title      = "Normal breast cell atlas (Reed et al.)",
    plot_name  = "Reed et al. - Normal breast cell atlas",
    cells_file  = "reed_cells.tsv",
    paper      = "Reed et al. (2024) Nat Genet 56(4):652–662",
    doi        = "https://doi.org/10.1038/s41588-024-01688-9",
    collection = "https://cellxgene.cziscience.com/collections/48259aa8-f168-4bf5-b797-af8e88da6637",
    ## the CELLxGENE dataset version(s) the cubes were built from, shown after the link
    data_version = paste("versions: epithelial 5f7a4238-88af-4984-aa28-9c68f8902470,",
                       "stromal 5bfb270a-9e69-4f52-8872-bd19ac44fbe3,",
                       "immune ef77cde8-9a2a-4362-ab08-510d2ec80f60"),
    n_cells    = 774644,
    n_genes    = 33604,
    n_donors   = 55,
    ## the grouping levels, finest first; value = n groups
    ## Each level says which cube columns it is built from: `group_col` names the groups,
    ## `parent_col` the level they nest in (shown beside them), `count_col` how many
    ## finer units each one holds. Coarser levels are sums of the finest, so they carry
    ## their own order, which comes from the cell table, as do the number of groups (`n`), the
    ## order of the facets and that of the rows within them.
    levels     = list(
      cell_type   = list(label = "Cell type",
                         group_col = "cell_type", parent_col = "compartment",
                         count_col = NULL, count_label = NULL),
      compartment = list(label = "Compartment",
                         group_col = "compartment", parent_col = NULL,
                         count_col = "n_cell_types", count_label = "Cell types")
    ),
    level_noun = c(cell_type = "cell types", compartment = "compartments"),
    donor_sets = NULL,
    donor_views = NULL,
    cube_file  = "reed_hbca_cell_type_stats.rds",
    cells_line = "774,644 cells · 55 donors · %d cell types in %d compartments",
    ## how the deposited matrix was normalized
    lognorm    = "Scanpy lognorm",
    caption    = "Data from Reed et al., 2024, Nature Genetics."
  ),
  yan = list(
    label      = "Triple-negative breast cancer (Yan)",
    title      = "Triple-negative breast cancer atlas (Yan et al.)",
    plot_name  = "Triple-negative breast cancer",
    cells_file  = "yan_cells.tsv",
    paper      = "Yan et al. (2026) Nature 654:1088–1097",
    doi        = "https://doi.org/10.1038/s41586-026-10469-9",
    collection = "https://cellxgene.cziscience.com/collections/ceef2841-5333-46ac-92ef-ccbe0c20fe55",
    ## the CELLxGENE dataset version(s) the cubes were built from, shown after the link
    data_version = "version e94bd3cc-6271-424a-baac-12f8eb320a0e",
    n_cells    = 427466,
    n_genes    = 32354,
    n_donors   = 101,
    levels     = list(
      cell_state = list(label = "Cell state",
                        group_col = "cell_state", parent_col = "cell_type",
                        count_col = "n_donors", count_label = "Donors"),
      cell_type  = list(label = "Cell type",
                        group_col = "cell_type", parent_col = NULL,
                        count_col = "n_states", count_label = "Cell states"),
      compartment = list(label = "Compartment",
                         group_col = "compartment", parent_col = NULL,
                         count_col = "n_states", count_label = "Cell states")
    ),
    level_noun = c(cell_state = "cell states", cell_type = "cell types", compartment = "compartments"),
    ## the precalculated cubes: id -> label, number of donors and cube file in data/
    donor_sets = list(
      all      = list(label = "All donors", n = 101, file = "yan_tnbc_cell_state_stats.rds"),
      basal    = list(label = "Basal",      n = 80,  file = "yan_tnbc_cell_state_stats_basal.rds"),
      nonbasal = list(label = "Non-Basal",  n = 10,  file = "yan_tnbc_cell_state_stats_nonbasal.rds")
    ),
    ## what the sidebar's Donors choice offers: a view is one cube, or several that are compared
    ## (`sets`, ids of donor_sets; Non-Basal first, as in the figures). `text_order` is the order
    ## in which sentences name them, where it differs.
    donor_views = list(
      all     = list(label = "All donors",         sets = "all"),
      compare = list(label = "Basal vs non-Basal", sets = c("nonbasal", "basal"),
                     text_order = c("basal", "nonbasal"))
    ),
    ## under each count column of the comparison; %s is the donor group. Three lines: the two
    ## columns are side by side, and the labels of two lines would run into each other
    compare_cells_label = "Cells from\n%s\ntumors",
    ## the second comparison figure, bars to the left and right of 0: two groups only
    compare_bars  = TRUE,
    ## the parent strips of the comparison figures are this many points under the size that fits
    compare_strip_trim = 1,
    cells_line = "427,466 cells · 101 donors · %d cell states in %d cell types and %d compartments",
    lognorm    = "Scanpy lognorm",
    caption    = "Data from Yan et al., 2026, Nature."
  ),
  chen = list(
    label      = "Integrated breast cancer atlas (Chen)",
    title      = "Integrated breast cancer atlas (Chen et al.)",
    plot_name  = "Breast cancer atlas",
    cells_file  = "chen_cells.tsv",
    ## under each count column of the comparison; %s is the donor group
    compare_cells_label = "Cells from\n%s tumors",
    ## the figures' strips name the cell types by their short codes (see parent_strip())
    strip_codes = TRUE,
    paper      = "Chen et al. (2026) NAR Genomics and Bioinformatics 8:lqaf217",
    doi        = "https://doi.org/10.1093/nargab/lqaf217",
    collection = "https://cellxgene.cziscience.com/collections/9432ae97-4803-4b9f-8f64-2b41e42ad3cb",
    ## the CELLxGENE dataset version(s) the cubes were built from, shown after the link
    data_version = "version 0fbf6fa3-8463-46ab-bda8-9703848b58db",
    n_cells    = 588985,
    n_genes    = 37389,
    n_donors   = 134,
    levels     = list(
      cell_state = list(label = "Cell state",
                        group_col = "cell_state", parent_col = "cell_type",
                        count_col = "n_donors", count_label = "Donors"),
      cell_type  = list(label = "Cell type",
                        group_col = "cell_type", parent_col = NULL,
                        count_col = "n_states", count_label = "Cell states"),
      compartment = list(label = "Compartment",
                         group_col = "compartment", parent_col = NULL,
                         count_col = "n_states", count_label = "Cell states")
    ),
    level_noun = c(cell_state = "cell states", cell_type = "cell types", compartment = "compartments"),
    ## `note` is shown under the sidebar choice
    donor_sets = list(
      all  = list(label = "All donors", n = 134, file = "chen_bca_cell_state_stats.rds"),
      er   = list(label = "ER+",   n = 67, file = "chen_bca_cell_state_stats_er.rds"),
      her2 = list(label = "HER2+", n = 22, file = "chen_bca_cell_state_stats_her2.rds",
                  note = "The HER2+ group includes tumors that are also ER+ (at least 6 of its 22 donors)."),
      tnbc = list(label = "TNBC",  n = 45, file = "chen_bca_cell_state_stats_tnbc.rds")
    ),
    donor_views = list(
      all     = list(label = "All donors",             sets = "all"),
      er      = list(label = "ER+",                    sets = "er"),
      her2    = list(label = "HER2+",                  sets = "her2"),
      tnbc    = list(label = "TNBC",                   sets = "tnbc"),
      compare = list(label = "ER+ vs HER2+ vs TNBC",   sets = c("er", "her2", "tnbc"))
    ),
    compare_bars  = FALSE,
    cells_line = "588,985 cells · 134 donors (67 ER+, 22 HER2+, 45 TNBC) · %d cell states in %d cell types and %d compartments",
    lognorm    = "Seurat LogNormalize",
    caption    = "Data from Chen et al., 2026, NAR Genomics and Bioinformatics."
  )
)
DATASETS <- lapply(DATASETS, with_cell_table)

## Where the color scale is clipped by default: the fine level, where one very
## group-restricted gene can reach a z-score of 5+ and flatten the rest. At the coarser levels
## the largest attainable z is much smaller (1.15 over 3 groups, where a +/-2 clip could never
## engage; 2.47 over 8), and it is left off (NULL = limits set to the observed maximum).
default_clip <- function(ds, level) {
  if (level == names(DATASETS[[ds]]$levels)[1]) 2 else NULL
}

dataset_choices <- function() {
  setNames(names(DATASETS), vapply(DATASETS, `[[`, "", "label"))
}

level_choices <- function(ds) {
  lv <- DATASETS[[ds]]$levels
  setNames(names(lv), vapply(lv, `[[`, "", "label"))
}

donor_choices <- function(ds) {
  views <- DATASETS[[ds]]$donor_views
  if (is.null(views)) return(NULL)
  setNames(names(views), vapply(views, `[[`, "", "label"))
}

## "a", "a and b", "a, b and c"
and_list <- function(x) {
  if (length(x) < 2) return(x)
  paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
}

## the donor sets of a view, in the order sentences name them
view_sets <- function(ds, view) {
  v <- DATASETS[[ds]]$donor_views[[view]]
  DATASETS[[ds]]$donor_sets[if (is.null(v$text_order)) v$sets else v$text_order]
}

## Genes typed into the box: separated like genes.txt (newlines, spaces, tabs, commas,
## semicolons), '#' starts a comment. Symbols or Ensembl IDs.
parse_genes <- function(txt) {
  if (is.null(txt) || !nzchar(txt)) return(character())
  lines <- sub("#.*$", "", strsplit(txt, "\n", fixed = TRUE)[[1]])
  g <- unlist(strsplit(lines, "[[:space:],;]+"))
  unique(g[nzchar(g)])
}

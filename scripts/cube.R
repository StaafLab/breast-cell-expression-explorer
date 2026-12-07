## cube.R -- load a stats cube and turn a gene list into the summary table.
##
## A cube holds, per (gene x finest group), three additive quantities: `sum`, `sumsq`
## and `nexpr`, plus a `groups` table with `n_cells`. Everything reported here -- mean,
## SD, % expressing, mean over expressing cells, z-score -- is derived from those, as in
## the 02a/02b scripts of Reed/ and Yan/. Coarser levels are sums of the finest, so they
## are exact, and their z-scores are recomputed over the coarser means.

DATA_DIR <- "data"

## Loaded cubes are kept for the life of the R process, so every session and every
## change of gene list after the first read of a cube is instant.
.cube_cache <- new.env()

cube_path <- function(ds, donors = NULL) {
  d <- DATASETS[[ds]]
  file.path(DATA_DIR, if (is.null(d$donor_sets)) d$cube_file else d$donor_sets[[donors]]$file)
}

cube_available <- function(ds, donors = NULL) file.exists(cube_path(ds, donors))

## Whether every cube a view of the Donors choice needs is there (a view may be two cubes, see
## `donor_views` in datasets.R); for a dataset without views, whether its cube is.
view_available <- function(ds, view = NULL) {
  views <- DATASETS[[ds]]$donor_views
  if (is.null(views)) return(cube_available(ds, NULL))
  all(vapply(views[[view]]$sets, function(s) cube_available(ds, s), NA))
}

## Gives the cube's groups the coarser levels of the dataset's cell table (tables/, see
## cell_tables.R), in place of any the cube was built with, so that regrouping needs no new cube.
## A group the table does not list is an error: its cells would silently drop out of the sums.
## A cube that did not come with the level above the finest (Chen's holds cell states only) is
## also put in the table's order.
add_hierarchy <- function(cube, ds) {
  dset   <- DATASETS[[ds]]
  levels <- names(dset$levels)
  at     <- match(cube$groups[[levels[1]]], dset$cells[[levels[1]]])
  if (anyNA(at))
    stop("Not listed in tables/", dset$cells_file, ": ",
         paste(unique(cube$groups[[levels[1]]][is.na(at)]), collapse = ", "), call. = FALSE)
  reorder <- !levels[2] %in% names(cube$groups)
  for (l in levels[-1]) cube$groups[[l]] <- dset$cells[[l]][at]
  if (reorder) {
    o <- order(at)
    cube$groups <- cube$groups[o, ]
    for (m in c("sum", "sumsq", "nexpr")) cube[[m]] <- cube[[m]][, o, drop = FALSE]
  }
  cube
}

## A cube may keep groups without any cells (Chen: a cell state a subgroup does not have), so that
## the subgroups line up column for column. They are dropped unless `keep_empty` is set, as the
## comparison of subgroups sets it.
get_cube <- function(ds, donors = NULL, keep_empty = FALSE) {
  path <- cube_path(ds, donors)
  if (!file.exists(path)) return(NULL)
  if (is.null(.cube_cache[[path]]))
    .cube_cache[[path]] <- add_hierarchy(readRDS(path), ds)
  cube <- .cube_cache[[path]]
  has <- cube$groups$n_cells > 0
  if (!keep_empty && !all(has)) {
    cube$groups <- cube$groups[has, ]
    for (m in c("sum", "sumsq", "nexpr")) cube[[m]] <- cube[[m]][, has, drop = FALSE]
  }
  cube
}

## Gene symbols or Ensembl IDs, case-insensitive. The symbol is tried first and the ID
## only when no symbol matches, as in the 02 scripts. A symbol can belong to several
## Ensembl IDs; all of them are returned.
match_genes <- function(cube, queries) {
  sym <- toupper(cube$genes$symbol)
  ens <- toupper(cube$genes$ensembl_id)
  hits <- lapply(queries, function(q) {
    i <- which(sym == toupper(q))
    if (!length(i)) i <- which(ens == toupper(q))
    i
  })
  found <- data.frame(query = rep(queries, lengths(hits)),
                      row   = unlist(hits, use.names = FALSE),
                      stringsAsFactors = FALSE)
  ## a gene asked for twice (its symbol and its ID, say) is reported once
  found <- found[!duplicated(found$row), ]
  ## and is named by its symbol, however it was asked for; the typed text stays only where
  ## the gene has no symbol
  symbol <- cube$genes$symbol[found$row]
  found$query <- ifelse(is.na(symbol) | !nzchar(symbol), found$query, symbol)
  list(
    found   = found,
    missing = queries[lengths(hits) == 0]
  )
}

## Sum the columns of a genes x groups matrix into one column per coarse group.
## An explicit loop rather than aggregate(), so the columns come out in the order asked.
collapse_cols <- function(M, col_of, lvls) {
  out <- matrix(0, nrow(M), length(lvls), dimnames = list(rownames(M), lvls))
  for (j in seq_along(lvls)) out[, j] <- rowSums(M[, col_of == j, drop = FALSE])
  out
}

## The summary table as the Table tab shows it and the download holds it: the groups by their
## names in the cell table, as in the figures, with their compartment and, for cell states and
## cell types, their short code. These columns take the place of the id columns and are named
## as in the cell tables (compartment_name, cell_type_name, cell_state_code, ...).
label_table <- function(d, ds, level) {
  dset   <- DATASETS[[ds]]
  parent <- dset$levels[[level]]$parent_col
  id     <- d[[dset$levels[[level]]$group_col]]
  comp   <- dset$cells$compartment[match(id, dset$cells[[level]])]

  groups <- data.frame(compartment_name = group_labels(ds, "compartment", comp))
  if (!is.null(parent) && parent != "compartment")
    groups[[paste0(parent, "_name")]] <- group_labels(ds, parent, d[[parent]])
  if (level != "compartment") {
    groups[[paste0(level, "_name")]] <- group_labels(ds, level, id)
    groups[[paste0(level, "_code")]] <- group_labels(ds, level, id, "codes")
  }

  ids    <- intersect(names(d), c(parent, dset$levels[[level]]$group_col))
  before <- names(d)[seq_len(min(match(ids, names(d))) - 1)]
  cbind(d[before], groups, d[setdiff(names(d), c(before, ids))])
}

## The summary table for the genes in `rows` (row numbers in the cube) at one level.
## Columns follow the 02 scripts' TSVs: query, symbol, ensembl_id, the group columns,
## n_cells, n_expressing, pct_expressing, mean_expr, sd_expr, mean_expr_in_expressing
## and mean_expr_scaled, one row per gene x group.
summarise_genes <- function(cube, ds, level, found) {
  spec <- DATASETS[[ds]]$levels[[level]]
  grp  <- cube$groups
  fine <- level == names(DATASETS[[ds]]$levels)[1]
  rows <- found$row

  S <- cube$sum[rows, , drop = FALSE]
  Q <- cube$sumsq[rows, , drop = FALSE]
  N <- cube$nexpr[rows, , drop = FALSE]

  if (fine) {
    labels  <- grp[[spec$group_col]]
    n_cells <- grp$n_cells
    parent  <- if (!is.null(spec$parent_col)) grp[[spec$parent_col]]
    count   <- if (!is.null(spec$count_col)) grp[[spec$count_col]]
  } else {
    ## every finer group belongs to exactly one coarse group; the roll-up depends on it
    child <- names(DATASETS[[ds]]$levels)[1]
    if (anyDuplicated(grp[[DATASETS[[ds]]$levels[[child]]$group_col]]))
      stop("A finer group appears under more than one ", spec$group_col, ".")
    labels  <- spec$order[spec$order %in% grp[[spec$group_col]]]
    labels  <- c(labels, sort(setdiff(unique(grp[[spec$group_col]]), labels)))
    col_of  <- match(grp[[spec$group_col]], labels)
    S <- collapse_cols(S, col_of, labels)
    Q <- collapse_cols(Q, col_of, labels)
    N <- collapse_cols(N, col_of, labels)
    n_cells <- as.vector(tapply(grp$n_cells, factor(grp[[spec$group_col]], labels), sum))
    parent  <- NULL
    ## the number of finer groups that have cells (all of them, unless a cube keeps empty ones)
    count   <- as.vector(table(factor(grp[[spec$group_col]][grp$n_cells > 0], labels)))
  }

  G      <- length(labels)
  n_mat  <- matrix(n_cells, nrow(S), G, byrow = TRUE)
  mean_e <- S / n_mat
  ## population SD over all cells of the group, zeros included
  var_e  <- pmax(Q / n_mat - mean_e^2, 0)

  ## z-score across the groups, within each gene; a gene expressed nowhere has no spread
  scaled <- t(scale(t(mean_e)))
  scaled[is.na(scaled)] <- 0
  ## a group without cells has no values at all, rather than zeros
  empty <- n_cells == 0
  scaled[, empty] <- NA
  var_e[, empty]  <- NA
  mean_e[, empty] <- NA

  g <- nrow(S)
  d <- data.frame(
    query      = rep(found$query, each = G),
    symbol     = rep(cube$genes$symbol[rows], each = G),
    ensembl_id = rep(cube$genes$ensembl_id[rows], each = G),
    stringsAsFactors = FALSE
  )
  if (!is.null(parent)) d[[spec$parent_col]] <- rep(parent, times = g)
  d[[spec$group_col]] <- rep(labels, times = g)
  if (!is.null(count))  d[[spec$count_col]]  <- rep(count, times = g)
  d$n_cells        <- rep(n_cells, times = g)
  d$n_expressing   <- as.vector(t(N))
  d$pct_expressing <- d$n_expressing / d$n_cells * 100
  d$mean_expr      <- as.vector(t(mean_e))
  d$sd_expr        <- sqrt(as.vector(t(var_e)))
  d$mean_expr_in_expressing <- as.vector(t(S)) / d$n_expressing
  d$mean_expr_in_expressing[!is.finite(d$mean_expr_in_expressing)] <- 0
  none <- d$n_cells == 0
  d$pct_expressing[none] <- NA
  d$mean_expr_in_expressing[none] <- NA
  d$mean_expr_scaled <- as.vector(t(scaled))

  num <- vapply(d, is.numeric, NA)
  d[num] <- lapply(d[num], round, digits = 6)
  d
}

## cell_tables.R -- the cell groups of each dataset: which cell type and compartment every
## finest group belongs to, what the figures call each, and the order they run in. All of it is
## read from tables/<dataset>_cells.tsv: edit those, nothing here, and restart the app.
##
## A table is tab-separated, one row per finest group of the cube (Reed: cell type; Yan and
## Chen: cell state), with these columns, coarsest level first:
##   <level>        the group's id: compartment, cell_type, cell_state. For the finest level it
##                  is the cube's label and must not be changed (it is how the group is found);
##                  the coarser ids are yours to define, and every group sits in exactly one of
##                  the level above.
##   <level>_name   what the figures, the Table and the download show (empty: the id)
##   <level>_code   short code of a cell state or cell type, the "Short codes" labels (empty:
##                  the name). Required for the finest level, optional for cell_type where
##                  that is not the finest. Compartments have none.
## Row order is the order down the figures; the rows of one compartment, and of one cell type,
## must be next to each other.
## Other columns are ignored.
##
## This file is read before datasets.R, which uses what it defines.

CELL_TABLE_DIR <- "tables"

## `levels`: the dataset's level ids, finest first
read_cell_table <- function(file, levels) {
  path <- file.path(CELL_TABLE_DIR, file)
  if (!file.exists(path)) stop("Missing cell table: ", path, call. = FALSE)
  fail  <- function(...) stop(path, ": ", ..., call. = FALSE)
  these <- function(x) paste(unique(x), collapse = ", ")

  ## quoted fields are allowed, as spreadsheet programs quote names that contain commas
  d <- read.delim(path, quote = "\"", colClasses = "character", check.names = FALSE,
                  encoding = "UTF-8", strip.white = TRUE, na.strings = character())
  fine  <- levels[1]
  coded <- paste0(setdiff(levels, "compartment"), "_code")
  need  <- c(rev(levels), paste0(rev(levels), "_name"), paste0(fine, "_code"))
  if (length(setdiff(need, names(d))))
    fail("missing column(s): ", these(setdiff(need, names(d))))
  d <- d[rowSums(d[need] != "") > 0, union(need, intersect(coded, names(d)))]   # blank lines are not groups
  for (col in setdiff(coded, names(d))) d[[col]] <- ""

  for (l in levels) if (!all(nzchar(d[[l]]))) fail("a row has no ", l)
  if (anyDuplicated(d[[fine]]))
    fail(fine, " listed twice: ", these(d[[fine]][duplicated(d[[fine]])]))

  ## an empty name is the id, an empty code the name
  for (col in c(paste0(levels, "_name"), coded)) {
    empty  <- !nzchar(d[[col]])
    source <- if (grepl("_code$", col)) sub("_code$", "_name", col) else sub("_name$", "", col)
    d[[col]][empty] <- d[[source]][empty]
  }

  for (i in seq_along(levels)) {
    l <- levels[i]
    ## one name and one code per group; two groups sharing one would look like one group
    for (what in c("name", if (l != "compartment") "code")) {
      pairs <- unique(d[c(l, paste0(l, "_", what))])
      if (anyDuplicated(pairs[[1]]))
        fail("two ", what, "s for the ", l, " ", these(pairs[[1]][duplicated(pairs[[1]])]))
      if (anyDuplicated(pairs[[2]]))
        fail("two ", l, " groups have the ", what, " ", these(pairs[[2]][duplicated(pairs[[2]])]))
    }
    if (i == length(levels)) next
    parent <- levels[i + 1]
    pairs  <- unique(d[c(l, parent)])
    if (anyDuplicated(pairs[[1]]))
      fail(l, " in more than one ", parent, ": ", these(pairs[[1]][duplicated(pairs[[1]])]))
    runs <- rle(d[[parent]])$values
    if (anyDuplicated(runs))
      fail("the rows of these are not next to each other: ", these(runs[duplicated(runs)]))
  }
  d
}

## A dataset's entry (datasets.R) with everything its cell table decides filled in.
with_cell_table <- function(dset) {
  levels <- names(dset$levels)
  fine   <- levels[1]
  tab    <- read_cell_table(dset$cells_file, levels)
  dset$cells <- tab

  ## per level, c(id = name) and, but for compartments, c(id = code)
  dset$labels <- lapply(setNames(levels, levels), function(l) {
    first <- !duplicated(tab[[l]])
    of <- function(what) setNames(tab[[paste0(l, "_", what)]][first], tab[[l]][first])
    list(name = of("name"), code = if (l != "compartment") of("code"))
  })
  ## whether the "Short codes" labels would change anything at a level
  for (l in levels)
    dset$levels[[l]]$has_codes <- !is.null(dset$labels[[l]]$code) &&
      any(dset$labels[[l]]$code != dset$labels[[l]]$name)

  for (l in levels)     dset$levels[[l]]$n     <- length(unique(tab[[l]]))
  for (l in levels[-1]) dset$levels[[l]]$order <- unique(tab[[l]])
  dset$levels[[fine]]$facet_order <- unique(tab[[levels[2]]])
  dset$levels[[fine]]$group_order <- tab[[fine]]

  ## the group counts in the line under the title, finest first
  counts <- lapply(levels, function(l) dset$levels[[l]]$n)
  dset$cells_line <- do.call(sprintf, c(list(dset$cells_line), counts))
  dset
}

## The display labels of the groups `x` (ids) of one level, in the figures, the Table and the
## download: their names, or with mode "codes" their short codes where the level has them.
group_labels <- function(ds, level, x, mode = "names") {
  l   <- DATASETS[[ds]]$labels[[level]]
  map <- if (mode == "codes" && !is.null(l$code)) l$code else l$name
  out <- unname(map[x])
  ifelse(is.na(out), x, out)
}

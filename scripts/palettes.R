## palettes.R -- the color scales the sidebar offers, used by every plot.
##
## Each palette gives three colors: `low` for the negative side of the z-score, `mid` at
## zero, `high` for the positive side. Where a value is not scaled (the raw mean, which
## cannot be negative) the scale runs from `mid` up to `high` and `low` is not used.
## To add a palette, add an entry here; the sidebar lists whatever is in PALETTES.

PALETTES <- list(
  blue_beige_red = list(
    label   = "Blue/beige/red",
    colours = c(low = "#2f5d7c", mid = "#f0ece4", high = "#a8402a")
  ),
  blue_beige_brown = list(
    label   = "Blue/beige/brown",
    colours = c(low = "#3f5288", mid = "#f0ece4", high = "#9c6420")
  ),
  gray_beige_orange = list(
    label   = "Gray/beige/orange",
    colours = c(low = "gray25", mid = "#f0ece4", high = "#b5501c")
  )
)

palette_choices <- function() {
  setNames(names(PALETTES), vapply(PALETTES, `[[`, "", "label"))
}

## the three colors of the chosen palette, falling back to the first if the id is unknown
palette_colours <- function(id) {
  if (is.null(id) || !id %in% names(PALETTES)) id <- names(PALETTES)[1]
  PALETTES[[id]]$colours
}

## a small gradient strip showing the chosen palette, drawn under the sidebar choice
palette_swatch <- function(id) {
  ## R color names such as "gray25" are not CSS colors: write every color as hex
  cols <- vapply(palette_colours(id), function(x) {
    do.call(rgb, c(as.list(grDevices::col2rgb(x)[, 1]), maxColorValue = 255))
  }, "")
  tags$div(
    class = "palette-swatch mb-3",
    style = sprintf("background: linear-gradient(to right, %s, %s, %s);",
                    cols[["low"]], cols[["mid"]], cols[["high"]])
  )
}

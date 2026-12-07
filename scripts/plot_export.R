## plot_export.R -- saving figures made by the plot_*.R scripts.
##
## Each figure is a list(plot, grob, width, height), the size being what it was laid out for. A PDF
## page is drawn from `plot`, laid out again with the PDF's own fonts.

## The footnote of every page: the app, the data set and, where it has one, the choice of donors,
## which always ends in "donors" once ("All donors", "HER2+ donors").
pdf_footnote <- function(ds, view = NULL) {
  d <- DATASETS[[ds]]
  said <- c(APP_NAME, d$label)
  if (!is.null(view)) {
    donors <- d$donor_views[[view]]$label
    said <- c(said, if (grepl("donors$", donors)) donors else paste(donors, "donors"))
  }
  paste0(paste(said, collapse = ". "), ".")
}

FOOT_PT <- 7       # size of the footnote
FOOT_IN <- 0.3     # height added below the figures for it

## Several figures in one PDF, each on a page of its own. A PDF has one page size, so it is
## the largest width and height of the set, and each figure is drawn at its own size in the
## top-left corner of its page: nothing is stretched, and a smaller figure just leaves more
## white below and to the right. `footnote` is written at the bottom left of every page, in room
## of its own under the figures.
save_pages_pdf <- function(file, figs, footnote) {
  w <- max(vapply(figs, `[[`, 0, "width"), text_w(footnote, FOOT_PT) + 0.3)
  h <- max(vapply(figs, `[[`, 0, "height")) + FOOT_IN
  draw <- function(open_device) {
    open_device(file, width = w, height = h, onefile = TRUE)
    on.exit(grDevices::dev.off())
    for (f in figs) {
      grid::grid.newpage()
      vp <- grid::viewport(x = 0, y = 1, just = c("left", "top"),
                           width = grid::unit(f$width, "in"), height = grid::unit(f$height, "in"))
      print(f$plot, newpage = FALSE, vp = vp)
      grid::grid.text(footnote, x = grid::unit(0.1, "in"), y = grid::unit(0.1, "in"),
                      just = c("left", "bottom"),
                      gp = grid::gpar(fontsize = FOOT_PT, col = "grey30"))
    }
  }
  ## Cairo draws with the same system fonts as the screen, so the PDF reads like the app, and
  ## it is tried first. But capabilities("cairo") only says R was built with Cairo, not that the
  ## Cairo (or Pango) library and its fonts can be loaded on this machine, so it is not trusted:
  ## if drawing with Cairo fails for any reason, the file is redrawn with R's own pdf() device,
  ## which needs no system library (it uses the built-in Helvetica instead of the system font).
  cairo_ok <- isTRUE(capabilities("cairo")) &&
    tryCatch({ draw(grDevices::cairo_pdf); TRUE },
             error = function(e) {
               message("cairo_pdf failed (", conditionMessage(e), "); using pdf() instead")
               FALSE
             })
  if (!cairo_ok) {
    unlink(file)
    draw(function(...) grDevices::pdf(..., useDingbats = FALSE))
  }
  invisible(file)
}

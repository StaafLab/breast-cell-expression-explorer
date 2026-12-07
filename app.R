## app.R -- gene explorer for the Reed (healthy breast), Yan (TNBC) and Chen (breast cancer by
## clinical subgroup) single-cell cubes.
##
## Run from the project root:   shiny::runApp("app")
##
## Tabs: Data & methods, Plots (sub-tabs: dot plot with cell counts, and the same numbers as bars), Table
## (gt summary). Yan and Chen have a Donors choice (datasets.R, `donor_views`): all donors, a
## subgroup, or a comparison of subgroups, which replaces the figures of the Plots tab by ones
## that compare them (scripts/plot_compare.R) and puts every group in the Table.

library(shiny)
library(bslib)
library(gt)
library(ggplot2)
library(patchwork)

## The code lives in scripts/ (cell_tables.R, cube.R, datasets.R, methods_ui.R, palettes.R,
## plot_compare.R, plot_dot.R, plot_export.R, plot_pct_bars.R, table_gt.R). Shiny only loads a
## folder called R/ by itself, so they are loaded here. Read as UTF-8 line by line, the way
## Shiny reads R/, because the labels contain non-ASCII text and source(encoding =) fails in a
## plain C locale. Their order does not matter: they define functions and constants, which only
## call each other once the app is running. The one exception is cell_tables.R, which
## datasets.R uses when it is read; in alphabetical order the first comes before the second.
## What the cell groups are and are called is in tables/, one file per dataset.
load_scripts <- function(dir, env) {
  for (f in sort(list.files(dir, pattern = "\\.R$", full.names = TRUE))) {
    lines <- readLines(f, encoding = "UTF-8", warn = FALSE)
    for (e in parse(text = lines, keep.source = FALSE, encoding = "UTF-8")) eval(e, env)
  }
}
load_scripts("scripts", environment())

PLOT_RES <- 110    # dpi of the figure on screen
PLOT_EMPTY_PX <- c(width = 500, height = 120)   # box of a figure that cannot be drawn yet

theme <- bs_theme(version = 5, bootswatch = "minty")

## ---- ui -----------------------------------------------------------------------

sidebar_ui <- sidebar(
  width = 360,

  radioButtons("dataset", "Data set", choices = dataset_choices()),

  ## one Donors choice for every dataset with donor views, so that each keeps its own selection;
  ## Reed gets no block at all
  lapply(names(Filter(function(d) !is.null(d$donor_views), DATASETS)), function(ds) {
    notes <- unlist(lapply(DATASETS[[ds]]$donor_sets, `[[`, "note"), use.names = FALSE)
    conditionalPanel(
      sprintf("input.dataset == '%s'", ds),
      radioButtons(paste0("donors_", ds), "Donors", choices = donor_choices(ds)),
      if (length(notes)) tags$small(class = "text-muted d-block mt-n2 mb-3", paste(notes, collapse = " "))
    )
  }),

  ## the note on what to type is part of the label, between "Genes" and the box
  textAreaInput(
    "genes",
    tagList(
      "Genes",
      tags$small(
        class = "text-muted d-block fw-normal",
        sprintf(paste("Gene symbols or Ensembl IDs are accepted.",
                      "Maximum %d genes in the plots and table (%d when comparing donor groups)."),
                MAX_PLOT_GENES, CMP_MAX_GENES)
      )
    ),
    rows = 6, value = "ESR1\nPGR\nERBB2",
    placeholder = "One per line, or separated by spaces or commas"
  ),
  ## the genes typed are used once this is clicked, not at every pause in typing
  actionButton("update_genes", "Update plots", class = "btn-primary btn-sm mt-n2 mb-3"),
  uiOutput("gene_status"),

  radioButtons("level", "Group by", choices = level_choices("reed")),

  ## one color scale for every plot; the strip underneath shows it
  selectInput("palette", "Color palette", choices = palette_choices()),
  uiOutput("palette_swatch")
)

## The options of the figures sit above them, in the Plots tab. They are plain inputs, so they
## keep their values while another tab is showing.
## true while the level shown has short codes that differ from its names
LABELS_JS <- paste(c("false", unlist(lapply(names(DATASETS), function(ds) {
  coded <- names(Filter(function(l) l$has_codes, DATASETS[[ds]]$levels))
  sprintf("(input.dataset == '%s' && input.level == '%s')", ds, coded)
}))), collapse = " || ")

plot_options_ui <- div(
  class = "plot-options d-flex flex-wrap align-items-start column-gap-4 row-gap-2 p-3 mb-3 rounded bg-body-tertiary",

  ## the same two choices in every view; "Mean expression" is over expressing cells only
  selectInput("colour_by", "Color",
              c("z-scored mean" = "mean_expr_scaled",
                "Mean expression" = "mean_expr_in_expressing"),
              width = "170px"),

  ## clipping only means something for z-scores
  conditionalPanel(
    "input.colour_by == 'mean_expr_scaled'",
    div(
      tags$label(class = "control-label", "Color scale"),
      div(class = "d-flex align-items-center column-gap-2",
          checkboxInput("clip", "Clip at \u00b1", TRUE, width = "auto"),
          conditionalPanel(
            "input.clip",
            div(class = "d-flex align-items-center column-gap-1",
                numericInput("clip_at", NULL, 2, min = 0.5, max = 10, step = 0.5, width = "75px"),
                tags$span("s.d."))
          ))
    )
  ),

  selectInput("dot_scale", "Percent scale", PERCENT_SCALE_CHOICES, width = "170px"),

  ## only where the dataset has short codes for the labels being drawn
  conditionalPanel(
    LABELS_JS,
    selectInput("labels", "Labels",
                c("Full names" = "names", "Short codes" = "codes"), width = "150px")
  )
)

## The download buttons of a tab, in a row at its top right.
DL_CLASS <- "btn-outline-primary btn-sm"
download_bar <- function(...) {
  div(class = "d-flex justify-content-end gap-2 mb-2", ...)
}

## URL of a file in www/ that changes whenever the file does
www_url <- function(file) paste0(file, "?v=", as.integer(file.mtime(file.path("www", file))))

ui <- page_sidebar(
  title = div(class = "app-title", APP_NAME,
              div(class = "app-subtitle", app_citation())),
  window_title = APP_NAME,
  ## the page scrolls; a table of many genes is taller than the window
  fillable = FALSE,
  theme = theme,
  sidebar = sidebar_ui,
  ## the file's modification time is in the URL, so a browser that cached an older copy
  ## fetches the new one instead of showing the app with stale styles
  tags$head(
    tags$link(rel = "stylesheet", href = www_url("app.css")),
    tags$script(src = www_url("app.js"))
  ),

  navset_card_underline(
    id = "tab",
    nav_panel("Data & methods", uiOutput("methods")),
    nav_panel(
      "Plots",
      ## what the figures show, above them
      uiOutput("plot_help"),
      uiOutput("current_selection"),
      ## downloads sit at the top right of every tab; here all the figures go in one PDF, one
      ## page each
      download_bar(downloadButton("download_pdf", "Download PDF (all plots)", class = DL_CLASS)),
      plot_options_ui,
      ## the figures of the chosen view
      uiOutput("plot_panels")
    ),
    nav_panel(
      "Table",
      download_bar(downloadButton("download_tsv", "Download TSV", class = DL_CLASS)),
      gt_output("table")
    )
  )
)

## ---- server -------------------------------------------------------------------

server <- function(input, output, session) {

  ## the grouping levels belong to the dataset
  observeEvent(input$dataset, {
    ## until the browser reports the new level, input$level is the old dataset's: wait for it
    ## instead of computing the table and plots for a level that is about to change
    freezeReactiveValue(input, "level")
    updateRadioButtons(session, "level", choices = level_choices(input$dataset))
  })

  ## the Labels option is about the groups of the level shown
  observe({
    req(input$dataset, input$level %in% names(DATASETS[[input$dataset]]$levels))
    updateSelectInput(session, "labels",
                      label = paste(DATASETS[[input$dataset]]$levels[[input$level]]$label, "labels"))
  })

  ## the plot's clip box follows the level (see default_clip()), and can still be changed
  observeEvent(input$level, {
    ds <- input$dataset
    req(input$level %in% names(DATASETS[[ds]]$levels))
    updateCheckboxInput(session, "clip", value = !is.null(default_clip(ds, input$level)))
  })

  ## donor views whose cubes are not in data/ yet stay listed but cannot be chosen
  session$onFlushed(function() {
    for (ds in names(Filter(function(d) !is.null(d$donor_views), DATASETS))) {
      gone <- Filter(function(id) !view_available(ds, id), names(DATASETS[[ds]]$donor_views))
      session$sendCustomMessage("disable-choices",
                                list(input = paste0("donors_", ds), values = as.list(gone),
                                     note = "not built yet"))
    }
  }, once = TRUE)

  ## ---- data for the current selection ---------------------------------------
  ## a view of the dataset's donors ("all", a subgroup, "compare"); NULL for a dataset without
  donors <- reactive(if (!is.null(DATASETS[[input$dataset]]$donor_views))
    input[[paste0("donors_", input$dataset)]])
  ## a comparison: several cubes, with the same genes in the same order
  comparing <- reactive(identical(donors(), "compare"))
  ## the list as it was at the last click of "Update plots" (at the start, the one the box opens with)
  genes  <- eventReactive(input$update_genes, parse_genes(input$genes), ignoreNULL = FALSE)
  ## the donor sets behind the view (ids of donor_sets), and their labels
  sets <- reactive(DATASETS[[input$dataset]]$donor_views[[donors()]]$sets)
  set_labels <- reactive(vapply(DATASETS[[input$dataset]]$donor_sets[sets()], `[[`, "", "label"))

  ## the cube the genes are looked up in; the comparison's cubes share its genes
  cube <- reactive({
    req(input$dataset)
    get_cube(input$dataset, if (comparing()) sets()[1] else donors())
  })

  hits <- reactive({
    req(cube())
    match_genes(cube(), genes())
  })

  ## the most genes the plots, the table and the download hold: the figures' limit
  gene_limit <- reactive(if (comparing()) CMP_MAX_GENES else MAX_PLOT_GENES)

  ## the summary table, all columns; the Table tab shows some, the download all
  summary_data <- reactive({
    ds <- input$dataset
    req(input$level %in% names(DATASETS[[ds]]$levels))
    ## validate() evaluates all its conditions before it reports any, and hits() stops silently
    ## while the cube is missing: so the checks that hits() needs come in a second call, once
    ## the first has shown its message
    validate(
      need(view_available(ds, donors()),
           if (comparing()) paste("The cubes of", and_list(unname(set_labels())), "are not in app/data/ yet.")
           else "The cube for this donor group is not in app/data/ yet."),
      need(length(genes()) > 0, "Enter at least one gene symbol or Ensembl ID.")
    )
    validate(
      need(nrow(hits()$found) > 0, "None of the entered genes were found."),
      need(nrow(hits()$found) <= gene_limit(),
           sprintf("The plots and the table show at most %d genes%s; %d were found. Remove some genes.",
                   gene_limit(), if (comparing()) " when comparing donor groups" else "", nrow(hits()$found)))
    )
    if (comparing()) {
      ## empty groups are kept, so that every donor set has the same rows
      tables <- lapply(sets(), function(s) {
        cs <- get_cube(ds, s, keep_empty = TRUE)
        stopifnot(identical(cube()$genes$ensembl_id, cs$genes$ensembl_id))
        summarise_genes(cs, ds, input$level, hits()$found)
      })
      compare_table(setNames(tables, set_labels()))
    } else {
      summarise_genes(cube(), ds, input$level, hits()$found)
    }
  })

  output$gene_status <- renderUI({
    g <- genes()
    if (!length(g)) return(tags$p(class = "text-muted", "No genes entered"))
    if (is.null(cube())) return(NULL)
    miss    <- hits()$missing
    matched <- nrow(hits()$found)    # genes, each counted once however many ways it was typed
    tagList(
      if (matched > 0)
        tags$p(class = "text-success mb-1", sprintf("\u2713 %d matched", matched)),
      if (length(miss))
        tags$p(class = "text-danger mb-1", "\u2717 Not found: ", paste(miss, collapse = ", ")),
      ## gene names change over time; point to where the current ones can be looked up
      if (length(miss))
        tags$p(
          class = "text-muted small",
          "Visit ",
          tags$a(href = "https://www.genecards.org", target = "_blank", rel = "noopener", "GeneCards"),
          " or ",
          tags$a(href = "https://www.genenames.org", target = "_blank", rel = "noopener", "HGNC"),
          " to check for updated gene names."
        )
    )
  })

  ## ---- table ----------------------------------------------------------------

  ## the color scale chosen in the sidebar, for every plot
  palette <- reactive(palette_colours(input$palette))
  output$palette_swatch <- renderUI(palette_swatch(input$palette))

  output$table <- render_gt({
    req(input$level %in% names(DATASETS[[input$dataset]]$levels))
    summary_gt(label_table(summary_data(), input$dataset, input$level), input$dataset, input$level)
  })

  ## clip of the plot's color scale; NULL = no clipping
  clip_value <- reactive({
    if (isTRUE(input$clip) && isTRUE(input$clip_at > 0)) input$clip_at
  })

  ## Name of a downloaded file: what it is, the selection it was made from, and the time of the
  ## download (local time, to the minute), e.g. plots_reed_cell_type_20261022_1634.pdf
  download_name <- function(kind, ext) {
    paste0(kind, "_", input$dataset, if (!is.null(donors())) paste0("_", donors()),
           "_", input$level, "_", format(Sys.time(), "%Y%m%d_%H%M"), ".", ext)
  }

  output$download_tsv <- downloadHandler(
    filename = function() download_name("gene_summary", "tsv"),
    content = function(file) {
      write.table(label_table(summary_data(), input$dataset, input$level), file,
                  sep = "\t", quote = FALSE, row.names = FALSE)
    }
  )

  ## ---- plot -----------------------------------------------------------------
  ## the labels option of the Plots tab, read by more than one of its figures
  label_mode <- reactive(if (identical(input$labels, "codes")) "codes" else "names")

  figure <- reactive({
    ## these figures stay bound for a moment after a comparison is chosen, when the table holds
    ## several donor groups: not theirs to draw
    req(!comparing())
    dot_figure(
      summary_data(), input$dataset, input$level,
      colour_by = input$colour_by,
      ## the clip applies to z-scores only
      clip_at   = if (input$colour_by == "mean_expr_scaled") clip_value(),
      dot_scale = input$dot_scale,
      labels    = label_mode(),
      palette   = palette()
    )
  })

  ## the same numbers as bars, under the same options as the dot plot
  pct_fig <- reactive({
    req(!comparing())
    pct_bar_figure(
      summary_data(), input$dataset, input$level,
      colour_by = input$colour_by,
      ## the clip applies to z-scores only, as for the dot plot
      clip_at   = if (input$colour_by == "mean_expr_scaled") clip_value(),
      labels = label_mode(), dot_scale = input$dot_scale, palette = palette()
    )
  })

  ## the size is a property of the figure; fall back to a small box while there is
  ## nothing to draw yet, so the message from validate() has somewhere to show
  fig_px <- function(fig, dim) function() {
    f <- tryCatch(fig(), error = function(e) NULL)
    if (is.null(f)) PLOT_EMPTY_PX[[dim]] else round(f[[dim]] * PLOT_RES)
  }

  ## A figure is shown at exactly the size it was laid out for, however wide the window is:
  ## the output gets that size in pixels, so the browser has nothing to stretch, and the box
  ## around it scrolls (see .plot-scroll in www/app.css). Until there is a figure -- no genes
  ## yet, say -- a small box carries the message from validate().
  fixed_plot_ui <- function(id, fig) renderUI({
    f    <- tryCatch(fig(), error = function(e) NULL)
    size <- if (is.null(f)) unname(PLOT_EMPTY_PX) else round(c(f$width, f$height) * PLOT_RES)
    plotOutput(id, width = paste0(size[1], "px"), height = paste0(size[2], "px"), fill = FALSE)
  })
  output$dotplot_ui <- fixed_plot_ui("dotplot", figure)

  output$dotplot <- renderPlot(
    draw_figure(figure()),
    width = fig_px(figure, "width"), height = fig_px(figure, "height"), res = PLOT_RES
  )

  output$pctplot_ui <- fixed_plot_ui("pctplot", pct_fig)

  output$pctplot <- renderPlot(
    draw_figure(pct_fig()),
    width = fig_px(pct_fig, "width"), height = fig_px(pct_fig, "height"), res = PLOT_RES
  )

  ## ---- comparison of donor groups ----------------------------------------------
  ## the figures, from the Table's stacked summary: its z-scores run within each donor group
  ## and are not used here, the figures work out their own from the means
  cmp_figs <- reactive({
    ## the figures stay bound for a moment after the view is changed, when the table has no
    ## donor groups to split
    req(comparing())
    d    <- summary_data()
    keep <- setdiff(names(d), "donor_group")
    labs <- unname(set_labels())
    compare_figures(
      setNames(lapply(labs, function(g) d[d$donor_group == g, keep]), labs),
      input$dataset, input$level,
      colour_by = input$colour_by,
      ## the clip applies to z-scores only
      clip_at   = if (input$colour_by == "mean_expr_scaled") clip_value(),
      dot_scale = input$dot_scale,
      labels    = label_mode(),
      palette   = palette()
    )
  })
  cmp_a <- reactive(cmp_figs()$a)
  cmp_b <- reactive(req(cmp_figs()$b))    # not every dataset has a second figure

  output$cmp_a_ui <- fixed_plot_ui("cmp_a_plot", cmp_a)
  output$cmp_a_plot <- renderPlot(
    draw_figure(cmp_a()), width = fig_px(cmp_a, "width"), height = fig_px(cmp_a, "height"), res = PLOT_RES
  )
  output$cmp_b_ui <- fixed_plot_ui("cmp_b_plot", cmp_b)
  output$cmp_b_plot <- renderPlot(
    draw_figure(cmp_b()), width = fig_px(cmp_b, "width"), height = fig_px(cmp_b, "height"), res = PLOT_RES
  )

  ## the Plots tab: its figures, each with a fixed size set by its content, in a box with scroll
  ## bars that shows it all. Each of two figures has a sub-tab of its own: Shiny draws only what is
  ## showing, so the dot plot does not wait for the bar plot.
  output$plot_panels <- renderUI({
    d <- DATASETS[[input$dataset]]
    box <- function(id) div(class = "plot-scroll", uiOutput(id))
    ## the sub-tab showing stays chosen when the panels are made again
    tabs <- function(dot_id, bar_id, bar_title = NULL) navset_pill(
      id = "plot_tab", selected = isolate(input$plot_tab),
      nav_panel("Dot plot", value = "dot", box(dot_id)),
      nav_panel("Bar plot", value = "bar", bar_title, box(bar_id))
    )
    if (!comparing()) {
      tabs("dotplot_ui", "pctplot_ui")
    } else if (isTRUE(d$compare_bars)) {
      tabs("cmp_a_ui", "cmp_b_ui",
           tags$h6(class = "fw-bold mb-2", "Non-Basal to the left and Basal to the right"))
    } else {
      tagList(tags$h6(class = "fw-bold mb-2", "Dot plot"), box("cmp_a_ui"))
    }
  })

  ## the Plots tab's figures in one PDF, one page each
  output$download_pdf <- downloadHandler(
    filename = function() download_name("plots", "pdf"),
    content = function(file) {
      save_pages_pdf(file, if (comparing()) Filter(Negate(is.null), unname(cmp_figs()))
                           else list(figure(), pct_fig()),
                     pdf_footnote(input$dataset, donors()))
    }
  )

  ## The download buttons are grayed out while there is nothing to save, instead of starting a
  ## download that fails.
  has_table <- reactive(!inherits(try(summary_data(), silent = TRUE), "try-error"))
  observe(session$sendCustomMessage("set-enabled", list(id = "download_tsv", enabled = has_table())))
  observe(session$sendCustomMessage("set-enabled", list(id = "download_pdf", enabled = has_table())))

  output$plot_help <- renderUI(plot_help_ui(input$dataset, donors()))

  output$current_selection <- renderUI({
    req(input$level %in% names(DATASETS[[input$dataset]]$levels))
    current_selection_ui(input$dataset, input$level, donors())
  })

  output$methods <- renderUI(methods_ui(input$dataset))
}

shinyApp(ui, server)

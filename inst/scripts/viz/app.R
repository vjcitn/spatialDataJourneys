## Choose a window on the xenpanc section, press "zoom", and get a new tab
## with every transcript in it and hover text saying how each one entered
## RCTD's call (see hover-guide.md).
##
##   Rscript -e 'shiny::runApp(system.file("scripts/viz", package = "spatialDataJourneys"))'
##
## SDJ_SRC, if set, is a spatialDataJourneys checkout to load with pkgload
## (see txwindow.R). Start-up loads the result (about 30 s); each zoom takes
## a few seconds to half a minute, depending on the window's size.

library(shiny)
library(bslib)
library(shinytoastr)
source("txwindow.R")

ctx <- txContext()
cells <- ctx$cells
ext <- list(x = range(cells$x), y = range(cells$y))

## Overview: each 25 µm bin coloured by its commonest call.
bin <- 25
bx <- floor((cells$x - ext$x[1]) / bin) + 1
by <- floor((cells$y - ext$y[1]) / bin) + 1
nb <- c(max(by), max(bx))
key <- (bx - 1) * nb[1] + by
top <- tapply(as.integer(cells$call), key, function(v) which.max(tabulate(v, nlevels(cells$call))))
ov <- matrix("#FFFFFF", nb[1], nb[2])
ov[as.integer(names(top))] <- tx_pal[top]

clamp <- function(v, lo, hi) min(max(v, lo), hi)
loc_half <- 250   # the locator shows 500 µm around the scope

ui <- page_navbar(
    id = "tabs", title = "xenpanc transcripts",
    header = useToastr(),
    nav_panel("Choose a window",
        layout_sidebar(
            sidebar = sidebar(
                selectInput("size", "Scope (µm square)", c(40, 60, 100), selected = 60),
                p("Click the overview to move to a region, then click the",
                  "locator to place the scope precisely."),
                verbatimTextOutput("where"),
                actionButton("zoom", "zoom", class = "btn-primary"),
                p(class = "small text-muted",
                  "The overview and locator show fitted cells only, by call.")),
            card(card_header("Overview: commonest call per 25 µm"),
                 plotOutput("overview", click = "ov_click", height = "330px")),
            card(card_header("Locator: 500 µm around the scope"),
                 plotOutput("locator", click = "loc_click", height = "520px")))),
    nav_panel("Reading the hovers", includeMarkdown("hover-guide.md"))
)

server <- function(input, output, session) {
    centre <- reactiveVal(c(6930, 1890))
    h <- reactive(as.numeric(input$size) / 2)
    place <- function(x, y) centre(c(clamp(x, ext$x[1] + h(), ext$x[2] - h()),
                                     clamp(y, ext$y[1] + h(), ext$y[2] - h())))
    observeEvent(input$ov_click, place(input$ov_click$x, input$ov_click$y))
    observeEvent(input$loc_click, place(input$loc_click$x, input$loc_click$y))

    output$where <- renderText(sprintf("centre (%.0f, %.0f) µm\nscope %s µm",
                                       centre()[1], centre()[2], input$size))

    ## y increases downwards, as in the morphology image
    output$overview <- renderPlot({
        c0 <- centre()
        par(mar = c(3, 3, 0.5, 0.5), mgp = c(1.8, 0.6, 0))
        plot(NA, xlim = ext$x, ylim = rev(ext$y), asp = 1, xlab = "x (µm)", ylab = "y (µm)")
        rasterImage(ov, ext$x[1], ext$y[1] + nb[1] * bin, ext$x[1] + nb[2] * bin, ext$y[1],
                    interpolate = FALSE)
        rect(c0[1] - loc_half, c0[2] - loc_half, c0[1] + loc_half, c0[2] + loc_half,
             border = "black", lwd = 2)
    })

    output$locator <- renderPlot({
        c0 <- centre(); hh <- h()
        xl <- c0[1] + c(-loc_half, loc_half); yl <- c0[2] + c(-loc_half, loc_half)
        w <- cells$x >= xl[1] & cells$x <= xl[2] & cells$y >= yl[1] & cells$y <= yl[2]
        par(mar = c(3, 3, 0.5, 0.5), mgp = c(1.8, 0.6, 0))
        plot(cells$x[w], cells$y[w], col = tx_pal[as.integer(cells$call[w])], pch = 16,
             cex = 0.7, xlim = xl, ylim = rev(yl), asp = 1, xlab = "x (µm)", ylab = "y (µm)")
        rect(c0[1] - hh, c0[2] - hh, c0[1] + hh, c0[2] + hh, border = "black", lwd = 2)
        legend("topright", legend = names(tx_pal)[-10], col = tx_pal[-10], pch = 16, cex = 0.75,
               bg = "white", inset = 0.01)
    })

    observeEvent(input$zoom, {
        c0 <- round(centre()); hh <- h()
        ## toastr messages go to the browser at once, before the work below
        toastr_info(sprintf("Reading transcripts and building the view for (%d, %d) µm. This can take up to a minute.",
                            c0[1], c0[2]),
                    title = "Working", timeOut = 0, extendedTimeOut = 0,
                    progressBar = FALSE, position = "top-center")
        t0 <- Sys.time()
        wd <- tryCatch(txWindowData(ctx, c0[1], c0[2], hh), error = function(e) e)
        if (inherits(wd, "error")) {
            toastr_clear_all()
            toastr_error(conditionMessage(wd), title = "Failed", position = "top-center")
            return()
        }
        w <- txWindowPlot(wd)
        id <- paste0("win", input$zoom)
        output[[id]] <- plotly::renderPlotly(w)
        roles <- table(wd$tx$role)
        nav_insert("tabs", select = TRUE, nav_panel(
            sprintf("(%d, %d) %g µm", c0[1], c0[2], 2 * hh),
            p(class = "small", sprintf("%d transcripts, %d cells. Roles: %s.",
                                       nrow(wd$tx), nrow(wd$cells),
                                       paste(names(roles), roles, sep = " ", collapse = "; "))),
            plotly::plotlyOutput(id, height = "820px")))
        toastr_clear_all()
        toastr_success(sprintf("Done in %.0f s.", as.numeric(Sys.time() - t0, units = "secs")),
                       position = "top-center")
    })
}

shinyApp(ui, server)

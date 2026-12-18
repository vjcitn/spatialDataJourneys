## Transcripts in a small window, with hover text saying how each one
## enters RCTD's call for the cell it was assigned to.
##
##   Rscript txhover.R cx cy h outdir
##
## cx, cy: window centre in microns; h: half-width in microns.
## Writes <outdir>/transcripts_<cx>_<cy>.html. The work is in txwindow.R,
## shared with the Shiny app (app.R); hover-guide.md explains the hovers.

args <- commandArgs(TRUE)
if (length(args) != 4) stop("usage: Rscript txhover.R cx cy h outdir")
cx <- as.numeric(args[1]); cy <- as.numeric(args[2]); h <- as.numeric(args[3])
outdir <- args[4]

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "txwindow.R"))

ctx <- txContext()
wd <- txWindowData(ctx, cx, cy, h)
f <- file.path(outdir, sprintf("transcripts_%g_%g.html", cx, cy))
htmlwidgets::saveWidget(txWindowPlot(wd), f, selfcontained = TRUE, title = "Transcripts and calls")
cat("wrote", f, "\n")
print(table(role = wd$tx$role))

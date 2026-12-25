## ---------------------------------------------------------------------
## Tiling. A tile specification is a recipe; makeTiles() applies it to
## coordinates and returns indices. Keeping the two apart means a
## user-supplied partition works without touching the pipeline.
## ---------------------------------------------------------------------

#' @export
print.sdjTileSpec <- function(x, ...) {
    cat(sprintf("<tile spec: %s>\n", x$kind))
    for (k in setdiff(names(x), "kind"))
        cat(sprintf("  %-12s %s\n", k, paste(format(x[[k]]), collapse = ", ")))
    invisible(x)
}

.mkSpec <- function(kind, ...) {
    structure(c(list(kind = kind), list(...)), class = c("sdjTileSpec", "list"))
}

#' Tile a section into a grid
#'
#' @param nx,ny grid divisions along x and y.
#' @param balance \code{"cells"} makes tiles of equal cell count, which is
#'   what bounds peak memory on a section with a dense tumour mass and
#'   sparse stroma; \code{"area"} makes tiles of equal extent, which keeps
#'   spatial neighbourhoods uniform but lets cell counts vary several-fold.
#' @return A tile specification for \code{\link{makeTiles}}.
#' @examples
#' set.seed(1)
#' ## cells dense at small x, sparse at large x
#' xy <- cbind(x = rexp(500, 1 / 20), y = runif(500, 0, 100))
#' tileGrid(3, 2)
#' ## equal cell counts per tile
#' lengths(makeTiles(xy, tileGrid(3, 2)))
#' ## equal areas: counts follow the density
#' lengths(makeTiles(xy, tileGrid(3, 2, balance = "area")))
#' @export
tileGrid <- function(nx = 6L, ny = 4L, balance = c("cells", "area")) {
    .mkSpec("grid", nx = as.integer(nx), ny = as.integer(ny),
            balance = match.arg(balance))
}

#' Tile a section into fixed-size squares
#'
#' @param width,height tile size in the units of the coordinates, which
#'   for an unmodified Xenium store is microns.
#' @return A tile specification for \code{\link{makeTiles}}.
#' @examples
#' set.seed(1)
#' xy <- cbind(x = runif(500, 0, 100), y = runif(500, 0, 100))
#' spec <- tileSize(50)
#' spec
#' ## four 50 x 50 squares
#' lengths(makeTiles(xy, spec))
#' @export
tileSize <- function(width, height = width) {
    .mkSpec("size", width = width, height = height)
}

#' Tile a section by a supplied partition
#'
#' @param f a factor or vector, one element per cell, naming each cell's
#'   tile. Useful when tiles should follow annotated regions rather than
#'   geometry.
#' @return A tile specification for \code{\link{makeTiles}}.
#' @examples
#' set.seed(1)
#' xy <- cbind(x = runif(500, 0, 100), y = runif(500, 0, 100))
#' region <- ifelse(xy[, "x"] < 30, "tumour", "stroma")
#' lengths(makeTiles(xy, tilePartition(region)))
#' @export
tilePartition <- function(f) .mkSpec("partition", f = f)

#' Apply a tile specification to coordinates
#'
#' @param coords two-column matrix of coordinates, one row per cell.
#' @param spec a specification from \code{\link{tileGrid}},
#'   \code{\link{tileSize}} or \code{\link{tilePartition}}.
#' @return A named list of integer index vectors into the rows of
#'   \code{coords}. Empty tiles are dropped.
#' @examples
#' set.seed(1)
#' xy <- cbind(x = runif(500, 0, 100), y = runif(500, 0, 100))
#' tiles <- makeTiles(xy, tileGrid(2, 2))
#' lengths(tiles)
#' ## row indices of xy: every cell is in exactly one tile
#' identical(sort(unlist(tiles, use.names = FALSE)), seq_len(nrow(xy)))
#' @export
makeTiles <- function(coords, spec) {
    if (!inherits(spec, "sdjTileSpec"))
        stop("spec must come from tileGrid(), tileSize() or tilePartition()",
             call. = FALSE)
    coords <- as.matrix(coords)
    if (ncol(coords) < 2L)
        stop("coords needs at least two columns", call. = FALSE)
    n <- nrow(coords)

    if (spec$kind == "partition") {
        f <- factor(spec$f)
        if (length(f) != n)
            stop("partition has length ", length(f), " but there are ", n,
                 " cells", call. = FALSE)
        out <- split(seq_len(n), f)
        return(out[lengths(out) > 0L])
    }

    if (spec$kind == "size") {
        fx <- cut(coords[, 1], breaks = seq(min(coords[, 1]),
                  max(coords[, 1]) + spec$width, by = spec$width),
                  include.lowest = TRUE, labels = FALSE)
        fy <- cut(coords[, 2], breaks = seq(min(coords[, 2]),
                  max(coords[, 2]) + spec$height, by = spec$height),
                  include.lowest = TRUE, labels = FALSE)
        out <- split(seq_len(n), sprintf("t%03d_%03d", fx, fy))
        return(out[lengths(out) > 0L])
    }

    ## grid. Equal-cell-count tiling is a nested rank split: cut the
    ## x-ordered cells into nx strips of equal count, then cut each strip's
    ## y-ordered cells into ny tiles. Equal-area is a plain coordinate cut.
    nx <- spec$nx; ny <- spec$ny
    out <- vector("list", nx * ny)
    nms <- character(nx * ny)
    k <- 0L
    if (spec$balance == "cells") {
        o <- order(coords[, 1])
        strips <- split(o, .bins(seq_along(o), nx))
        for (i in seq_along(strips)) {
            s <- strips[[i]]
            s <- s[order(coords[s, 2])]
            sub <- split(s, .bins(seq_along(s), ny))
            for (j in seq_along(sub)) {
                k <- k + 1L
                out[[k]] <- sub[[j]]
                nms[k] <- sprintf("t%02d_%02d", i, j)
            }
        }
    } else {
        fx <- .bins(coords[, 1], nx)
        fy <- .bins(coords[, 2], ny)
        for (i in seq_len(nx)) for (j in seq_len(ny)) {
            k <- k + 1L
            out[[k]] <- which(fx == i & fy == j)
            nms[k] <- sprintf("t%02d_%02d", i, j)
        }
    }
    names(out) <- nms
    out <- out[seq_len(k)]
    out[lengths(out) > 0L]
}

## cut() refuses a single interval, but a 1-wide grid is legitimate.
.bins <- function(v, n) {
    if (n == 1L) return(rep(1L, length(v)))
    cut(v, n, labels = FALSE)
}

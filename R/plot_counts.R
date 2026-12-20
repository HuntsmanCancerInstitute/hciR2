#' Plot counts for selected genes
#'
#' @param x a tibble from \code{\link[hciR]{top_counts}}
#' @param intgroup column name in \code{attr(x, "colData")} to use for grouping
#' @param n total number of genes to plot, default 25
#' @param geom plot type: "jitter" (default), "point", "boxplot", or "violin"
#' @param ylab y-axis label
#' @param reorder level names to reorder factor levels on x-axis
#' @param ncol number of columns for facet_wrap
#' @param scales scales for facet_wrap, default fixed
#' @param \dots additional options passed to geom_jitter or other geom
#'
#' @note See \code{\link[hciR]{plot_interactions}} to plot many genes.
#'
#' @return A ggplot
#'
#' @author Chris Stubben
#'
#' @examples
#'  x <- hciR::top_counts(hciR::pasilla$results, hciR::pasilla$rlog, top = 12)
#'  plot_counts(x, "condition")
#' @export

plot_counts <- function(x, intgroup, n = 25, geom = "jitter", ylab = "Log2 counts",
                        reorder, ncol = NULL, scales = "fixed", ...) {
   samples <- attr(x, "colData")
   if (!tibble::is_tibble(x) || is.null(samples)) stop("x should be a tibble from top_counts")
   if (!intgroup %in% names(samples)) stop('intgroup is missing from attr(x, "colData")')

   counts <- t(hciR::as_matrix(x))
   if (ncol(counts) > n) counts <- counts[, seq_len(n), drop = FALSE]
   wide <- data.frame(samples[, intgroup, drop = FALSE], counts)
   group_column <- names(wide)[1L]
   long <- tidyr::gather(wide, -dplyr::all_of(group_column), key = "gene2", value = "count")
   if (!missing(reorder)) long[[group_column]] <- factor(long[[group_column]], levels = reorder)

   group <- as.name(group_column)
   if (geom %in% c("boxplot", "violin")) {
      plot <- ggplot2::ggplot(long, ggplot2::aes(x = !!group, y = !!quote(count), color = !!group))
      if (geom == "boxplot") {
         plot <- plot + ggplot2::geom_boxplot(show.legend = FALSE, ...)
      } else {
         plot <- plot + ggplot2::geom_violin(show.legend = FALSE, ...) +
            ggplot2::geom_boxplot(show.legend = FALSE, width = 0.1)
      }
   } else {
      points <- if (geom == "jitter") ggplot2::geom_jitter(...) else ggplot2::geom_point(...)
      plot <- ggplot2::ggplot(long, ggplot2::aes(x = !!group, y = !!quote(count), group = 1)) +
         points + ggplot2::stat_summary(fun = "mean", geom = "line")
   }
   plot + ggplot2::facet_wrap(~gene2, ncol = ncol, scales = scales) + ggplot2::ylab(ylab)
}

#' Format numbers for the Word tables with a fixed number of significant figures.
#' Used for the percentages, so that 9.9 prints as 9.90 and 0.035 as 0.0350.
#' ================================================

#' Format to `digits` significant figures, keeping trailing zeros
#'
#' @param x Numeric vector.
#' @param digits Number of significant figures.
#' @return Character vector; NA stays NA.
fmt_sig <- function(x, digits = 3) {
  out <- formatC(signif(x, digits), digits = digits, format = "fg", flag = "#")
  out <- sub("\\.$", "", out)   # "#" leaves a bare point on whole numbers ("100.")
  # An exact zero has no significant figures to show
  out[which(x == 0)] <- "0"
  out[is.na(x)] <- NA_character_
  out
}

#Theme
#' Claire's ggplot theme
#'
#' theme_classic() with black axis text and spaced axis titles.
#'
#' @param base_size Base font size. Default 14.
#' @param base_family Font family. Default 'Arial'.
#' @export
theme_claire <- function(base_size = 14, base_family = 'Arial') {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.title.y = element_text(margin = margin(r = 10)),
      axis.title.x = element_text(margin = margin(t = 10)),
      axis.text = element_text(colour = 'black')
    )
}

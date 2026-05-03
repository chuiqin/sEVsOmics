#' Launch the MSCs-sEVs Multi-Omics Shiny App
#'
#' @param ... Additional arguments passed to \code{shiny::runApp()}.
#'
#' @return This function does not return a value; it launches a Shiny app
#'   in the default web browser.
#' @export
#'
#' @examples
#' \dontrun{
#' run_app()
#' }
#'
#' @importFrom shiny runApp
run_app <- function(...) {
  app_dir <- system.file("shinyapp", package = "sEVsOmics")
  if (app_dir == "") {
    stop("Could not find shinyapp directory. Try reinstalling sEVsOmics",
      call. = FALSE)
  }
  shiny::runApp(app_dir, launch.browser = TRUE, ...)
}

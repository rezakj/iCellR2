#' Package attach / load hooks
#' @keywords internal
#' @noRd
NULL

.onAttach <- function(libname, pkgname) {
  ver <- utils::packageVersion(pkgname)
  packageStartupMessage(
    "iCellR2 v", ver, " - large-scale single-cell analysis with a familiar R interface.\n",
    "  SODA archives keep assays on disk - easy for millions of cells"
  )
}

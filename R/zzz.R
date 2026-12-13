.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    pkgname, " uses vegan::adonis2() to compute PERMANOVA R-squared values.\n",
    "If you publish results from this analysis, please cite vegan. ",
    'Run citation("vegan") for the reference.'
  )
}

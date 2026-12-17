#' @section Reproducing a problem:
#' Construction uses Mersenne-Twister, Inversion and Rejection. It restores
#' the caller's `RNGkind()` settings and `.Random.seed`, including an absent
#' seed. R keeps some state outside `.Random.seed`, such as a cached
#' Box-Muller draw. Use the default Inversion normal generator to preserve
#' the sequence of normal draws. Exact values can depend on R and numerical
#' libraries. To reuse the same arrays across sessions, save the problem
#' with [saveRDS()].

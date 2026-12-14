#' @name HDEL-package
#' @useDynLib HDEL
#' @importFrom Rcpp evalCpp
#' @importFrom stats model.frame model.matrix model.response
#' @importFrom utils head modifyList
#' @import methods
#' @aliases HDEL-package HDEL _PACKAGE
#' @docType package
#' @description
#' Fit high-dimensional empirical likelihood models with user-supplied
#' estimating equations. Define the model with \code{\link{Moment}} and
#' \code{\link{ELproblem}}, then use \code{\link{psolve}} for estimation,
#' \code{\link{infer}} for confidence intervals and \code{\link{overid_test}}
#' for the over-identification test.
#' @references
#' Chang, J., Tang, C. Y., & Wu, T. T. (2018). A new scope of penalized
#' empirical likelihood with high-dimensional estimating equations.
#' \emph{The Annals of Statistics}, \strong{46}, 3185--3216.
#' \doi{10.1214/17-AOS1655}.
#'
#' Chang, J., Chen, S. X., Tang, C. Y., & Wu, T. T. (2021).
#' High-dimensional empirical likelihood inference.
#' \emph{Biometrika}, \strong{108}, 127--147.
#' \doi{10.1093/biomet/asaa051}.
#'
#' Chang, J., Shi, Z., & Zhang, J. (2023). Culling the herd of moments with
#' penalized empirical likelihood. \emph{Journal of Business & Economic
#' Statistics}, \strong{41}, 791--805.
#' \doi{10.1080/07350015.2022.2071903}.
#'
#' Chang, J., Tang, C. Y., & Zhu, Y. (2025). Bayesian penalized empirical
#' likelihood and Markov chain Monte Carlo sampling.
#' \emph{Journal of the Royal Statistical Society Series B: Statistical
#' Methodology}, \strong{87}, 1127--1149.
#' \doi{10.1093/jrsssb/qkaf009}.
#' @keywords internal
"_PACKAGE"

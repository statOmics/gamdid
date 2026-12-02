#' gamdid: Differential distribution analysis for single cell proteomics
#'
#' `gamdid` detects differences in the full distribution (location and shape)
#' of features between groups in single cell proteomics data. Each feature's
#' intensities are binned into a histogram and modelled with a Poisson
#' generalized additive model (GAM) via \pkg{mgcv}; the resulting GAM p-value
#' is combined with an \pkg{msqrob2} location p-value through the harmonic
#' mean p-value. Designs with more than two groups are handled with an
#' omnibus test followed by post-hoc pairwise comparisons.
#'
#' The main functions are:
#' \itemize{
#'   \item [compDistr()]: run the differential distribution analysis on a
#'     `SummarizedExperiment` or `QFeatures` object.
#'   \item [topFeatures()]: rank features by their (adjusted) p-values.
#'   \item [visFit()]: visualize the fitted densities and highlight
#'     differential regions.
#' }
#'
#' See `vignette("vignette", package = "gamdid")` for a worked example.
#'
#' @keywords internal
"_PACKAGE"

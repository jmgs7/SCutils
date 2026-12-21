#' Calculate the cellular detection rate
#'
#' Given a feature X cell table of raw counts, calculate the scaled cellular detection
#' rate for each cell. The cellular detection rate of a cell is a number between
#' 0 and 1 representing the fraction of the total number of features measured
#' that have a count > 0 in that cell. It is useful as a covariate in
#' differential expression analyses. This function returns a vector of scaled CDRs.
#'
#' @param SeuratObject A Seurat object.
#' @return The Seurat object with an additional "CDR" metadata slot with the calculated cdr.
#' @examples
#' \dontrun{
#' SeuratObject <- CalculateCDR(SeuratObject)
#' }
#' @export
#'
CalculateCDR <- function(SeuratObject) {
  layers <- SeuratObject::Layers(SeuratObject, search = "counts")

  if (length(layers) > 1) {
    tmp <- SeuratObject |> SeuratObject::JoinLayers()
    SeuratObject$CDR <- scale(colMeans(
      SeuratObject::LayerData(tmp, assay = "RNA", layer = "counts") > 0
    ))
    # Delete tmp object.
    rm(tmp)
  } else {
    SeuratObject$CDR <- scale(colMeans(
      SeuratObject::LayerData(SeuratObject, assay = "RNA", layer = "counts") > 0
    ))
  }

  return(SeuratObject)
}

# Credit:
# https://github.com/csoneson/conquer_comparison/blob/master/scripts/apply_MASTcpmDetRate.R

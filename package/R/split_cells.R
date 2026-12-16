#' Split cells into training, validation and test sets
#'
#' Assigns each cell at random to the training, validation or test set, or
#' copies the assignments from another cell population (a cell type takes the
#' split of its whole tissue).
#'
#' @param cells Character vector of cell barcodes, in the order of the object.
#' @param config Settings from [scmp_config()]; its `split` section gives the
#'   proportions and the seed.
#' @param inherit_from Optional data frame with columns `cell_barcode` and
#'   `data_split`, such as the `split_cells()` result of the whole tissue. When
#'   given, each cell keeps its label from this table.
#'
#' @return A data frame with columns `cell_barcode` and `data_split`
#'   (`"train"`, `"validation"` or `"test"`), in the order of `cells`.
#' @export
split_cells <- function(cells, config = scmp_config(), inherit_from = NULL) {
  n_cells <- length(cells)
  if (n_cells == 0) stop("`cells` is empty")
  if (anyDuplicated(cells)) stop("`cells` has duplicated barcodes")

  if (!is.null(inherit_from)) {
    # Label of each cell from the other population's table
    labels <- inherit_from$data_split[match(cells, inherit_from$cell_barcode)]
    if (anyNA(labels)) stop(sum(is.na(labels)), " cells are not in `inherit_from`")
  } else {
    s <- config$split
    # Cells per set; the test set takes the remainder
    n_train <- floor(s$train * n_cells)
    n_val <- floor(s$validation * n_cells)
    # Random order of the cells, drawn as in the manuscript script
    set.seed(s$seed)
    shuffled <- sample(seq_len(n_cells))
    labels <- rep("test", n_cells)
    labels[shuffled[seq_len(n_train)]] <- "train"
    labels[shuffled[n_train + seq_len(n_val)]] <- "validation"
  }

  data.frame(cell_barcode = cells, data_split = labels, stringsAsFactors = FALSE)
}
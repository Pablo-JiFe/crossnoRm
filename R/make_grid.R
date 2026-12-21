
#' @export
train_grid_rec <-
  function(n_grids, train_ids) {
    stopifnot(is.character(train_ids) | !is.data.frame(train_ids))
    lapply(seq(0, 100, length.out = n_grids), function(i) {
      pcnt <- i / 100

      n_samp <- length(train_rec_id) * pcnt

      sample(train_rec_id, size = n_samp)

    })
  }

#' @export
test_grid_rec <-
  function(n_grids, test_ids) {
    lapply(seq(0, 100, length.out = n_grids), function(i) {
      stopifnot(is.character(test_ids) | !is.data.frame(test_ids))
      pcnt <- i / 100

      n_samp <- length(test_rec_id) * pcnt

      sample(test_rec_id, size = n_samp)

    })
  }

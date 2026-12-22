# Normalization functions for when normalizing single sets


#' @export
single_qn <-
  function(data) {

    stopifnot(is.data.frame(data) | tibble::is_tibble(data))

    stopifnot(all(sapply(data, is.numeric)))

    obj_matrix <- as.matrix(data)

    stopifnot(!any(is.na(obj_matrix)))

    QN_matrix <- preprocessCore::normalize.quantiles(x = obj_matrix, keep.names = TRUE)

    dimnames(QN_matrix) <- dimnames(obj_matrix)

    if (all(dim(QN_matrix) == dim(obj_matrix))) {
      print("single_qn ended")
      return(QN_matrix)
    } else{
      stop("Different dimension between output and input")
    }

  }




#' @export
npn_single <-
  function(data) {

    stopifnot(is.data.frame(data) | tibble::is_tibble(data))

    stopifnot(all(sapply(data, is.numeric)))

    obj_matrix <- as.matrix(data)

    stopifnot(!any(is.na(obj_matrix)))

    print(obj_matrix[1:5,1:5])
    npn_matrix <- huge::huge.npn(t(obj_matrix), npn.func = "shrinkage")

    print(npn_matrix[1:5,1:5])
    npn_matrix_t <- t(npn_matrix)

    dimnames(npn_matrix_t) <- dimnames(obj_matrix)

    print("npn_single ended")

    return(npn_matrix_t)
  }



#' @export
leave_single <-
  function(data) {

    stopifnot(is.data.frame(data) | tibble::is_tibble(data))

    stopifnot(all(sapply(data, is.numeric)))

    stopifnot(!any(is.na(data)))

    print("leave_single ended")
    return(data)

  }


#' @export
z_score <-
  function(obj) {

    stopifnot(is.data.frame(obj) | tibble::is_tibble(obj))

    stopifnot(all(sapply(obj, is.numeric)))

    stopifnot(!any(is.na(obj)))

    mean_gene <-
      rowMeans(obj)

    sd_gene <-
      apply(obj, 1, sd, na.rm = TRUE)

    scaled <- apply(obj, 2, function(i) {
                        (i - mean_gene) / (sd_gene + 1e-10)
                      })

    print("z_score ended")
    return(scaled)

  }



#' @export
z_score_single <-
  function(data) {

    stopifnot(is.data.frame(data) | tibble::is_tibble(data))

    stopifnot(all(sapply(data, is.numeric)))

    stopifnot(!any(is.na(data)))

    sc_obj <-
      z_score(data)

    print("z_score_single ended")
    return(sc_obj)

  }

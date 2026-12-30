# Normalization functions for when normalizing single sets

#' Quantile normalize a single data frame
#'
#' Recieves a data frame with variables in rows, samples sin columns
#' and gene names as rownames.
#'
#' This function transforms via quantile normalization a counts data frame
#' without using a reference frame
#'
#' It mostly relies on preprocessCore::normalize.qyuantiles function.
#'
#'
#' @param data Data frame to normalize
#' @return A quantile normalized matrix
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



#' Nonparametric normalization of a single data frame
#'
#' Recieves a data frame with variables in rows, samples sin columns
#' and gene names as rownames.
#'
#' This function transforms via non parametric normalization a counts data frame
#'
#' It mostly relies on huge::huge.npn function.
#'
#'
#' @param data Data frame to normalize
#' @return A nonparametric normalized matrix
#' @export
npn_single <-
  function(data) {

    stopifnot(is.data.frame(data) | tibble::is_tibble(data))

    stopifnot(all(sapply(data, is.numeric)))

    obj_matrix <- as.matrix(data)

    stopifnot(!any(is.na(obj_matrix)))

    npn_matrix <- huge::huge.npn(t(obj_matrix), npn.func = "shrinkage")

    npn_matrix_t <- t(npn_matrix)

    dimnames(npn_matrix_t) <- dimnames(obj_matrix)

    print("npn_single ended")

    return(npn_matrix_t)
  }


#' Does nothing to a single data frame
#'
#' Recieves a data frame with variables in rows, samples sin columns
#' and gene names as rownames.
#'
#' This function makes sure the object is a purely numeric data frame
#' and returns the same object
#'
#'
#'
#' @param data Data frame to leave
#' @return The same data frmae
#' @export
leave_single <-
  function(data) {

    stopifnot(is.data.frame(data) | tibble::is_tibble(data))

    stopifnot(all(sapply(data, is.numeric)))

    stopifnot(!any(is.na(data)))

    print("leave_single ended")
    return(data)

  }

#' Z score function
#'
#' Recieves a data frame with variables in rows, samples sin columns
#' and gene names as rownames.
#' Obtains means and standard deviation of each gene. And z scores by
#' substracting each gene value to its mean and dividing over standard deviation.
#'
#' A value of 1e-10 is added to the standard deviation to avoid errors for
#' values equal to
#'
#'
#'
#' @param obj Data frame to z score
#' @return Z scored data frame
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


#' Z score to a single data frame
#'
#' Recieves a data frame with variables in rows, samples sin columns
#' and gene names as rownames.
#'
#' This function utilizes z_score to z score a single data frame
#'
#'
#'
#' @param data Data frame to leave
#' @return Z scored data frame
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

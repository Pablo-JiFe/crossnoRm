# Normalization functions for when normalizing double sets

#' Concatenate 2 independent data sets
#'
#' Receives 2 data frames with variables in rows, samples sin columns
#' and gene names as rownames.
#'
#' This function joins via compatible gene names 2 data frames
#'
#' @param rna Rna seq data frame
#' @param microarray Microarray data frame
#' @return A single data frame
#' @export
conc_sets <-
  function(rna, microarray) {
    stopifnot((is.data.frame(rna) |
                 tibble::is_tibble(rna)) &
                (is.data.frame(microarray) |
                   tibble::is_tibble(microarray)))

    stopifnot((all(sapply(rna, is.numeric))) |
                (all(sapply(
                  microarray, is.numeric
                ))))

    stopifnot(!any(is.na(rna)))
    stopifnot(!any(is.na(microarray)))

    if (any(colnames(rna) %in% colnames(microarray))) {
      stop("Some patients are shared between RNA and microarray sets")
    } else {
      print("Different RNA and Microarray patients")
    }

    conc <- tibble::column_to_rownames(
      dplyr::left_join(
        tibble::rownames_to_column(microarray, "gene"),
        tibble::rownames_to_column(rna, "gene"),
        by = "gene"
      ),
      "gene"
    )

    return(conc)
  }

#' Quantile normalize 2 or 3 sets
#'
#' Receives 2 data frames with variables in rows, samples sin columns
#' and gene names as rownames. Recieves 3 when also including microarray test
#'
#' This function via preprocessCore::normalize.quantiles.use.target, quantile
#' normalizes the RNA seq data set using a reference set obtained from the
#' microarray train set via preprocessCore::normalize.quantiles.determine.target.
#'
#' Microarray data are not modified
#'
#' After normalizing RNAseq data it concatenates it with train microarray
#' when training and with test microarray when testing.
#'
#' @param rna Rna seq data frame. Either train or test sets
#' @param microarray Microarray train data frame
#' @param test FALSE when rna is a train rna set, TRUE when rna is a test rna set
#' @param microarray Data frame corresponding to microarray test set. NULL when
#'  no microarray test set is available
#' @return A single data frame. When test = FALSE a data frame with qn rna data
#' and non modified microarray data. When test = TRUE a qn rna data frame either
#'  with or without the test microarray data
#' @export
double_qn <-
  function(rna,
           microarray,
           test = FALSE,
           microarray_test = NULL) {
    stopifnot(
      (is.data.frame(rna) || tibble::is_tibble(rna)) &&
        (is.data.frame(microarray) ||
           tibble::is_tibble(microarray)),
      all(vapply(rna, is.numeric, logical(1))),
      all(vapply(microarray, is.numeric, logical(1))),!anyNA(rna),!anyNA(microarray)
    )

    if (any(colnames(rna) %in% colnames(microarray))) {
      stop("Some patients are shared between RNA and microarray sets")
    } else {
      message("Different RNA and Microarray patients")
    }


    rna_matrix <- as.matrix(rna)
    microarray_matrix <- as.matrix(microarray)
    storage.mode(rna_matrix) <- "double"
    storage.mode(microarray_matrix) <- "double"

    common_genes <- rownames(microarray_matrix)
    stopifnot(!is.null(common_genes), !is.null(rownames(rna_matrix)))

    if (!identical(rownames(rna_matrix), common_genes)) {
      idx <- match(common_genes, rownames(rna_matrix))
      stopifnot(!anyNA(idx))
      rna_matrix <- rna_matrix[idx, , drop = FALSE]
    } else {
      message("Genes in same order")
    }

    stopifnot(
      is.matrix(rna_matrix),
      storage.mode(rna_matrix) == "double",
      is.matrix(microarray_matrix),
      storage.mode(microarray_matrix) == "double",!anyNA(rna_matrix),
      !anyNA(microarray_matrix)
    )

    stopifnot(nrow(microarray_matrix) == nrow(rna_matrix))

    stopifnot(all(rownames(microarray_matrix) == rownames(rna_matrix)))

    target_vec <- preprocessCore::normalize.quantiles.determine.target(x = microarray_matrix)
    storage.mode(target_vec) <- "double"

    QN_rna_matrix <- preprocessCore::normalize.quantiles.use.target(x = rna_matrix, target = target_vec, copy = TRUE)
    dimnames(QN_rna_matrix) <- dimnames(rna_matrix)

    if (!test) {
      qn_normalized <-
        tibble::column_to_rownames(
          dplyr::left_join(
            tibble::rownames_to_column(as.data.frame(QN_rna_matrix), "gene_name"),
            tibble::rownames_to_column(as.data.frame(microarray_matrix), "gene_name"),
            by = "gene_name"
          ),
          "gene_name"
        )
    } else if (test & (is.null(microarray_test) | !any(microarray_test))) {
      qn_normalized <- as.data.frame(QN_rna_matrix)
    }  else if (test &
                any(!!microarray_test) && nrow(microarray_test) > 0) {
      qn_normalized <- conc_sets(as.data.frame(QN_rna_matrix), microarray_test)
    }

    message("double_qn ended")
    return(qn_normalized)
  }

#' Training Distribution Matching 2 or 3 sets
#'
#' Receives 2 data frames with variables in rows, samples sin columns
#' and gene names as rownames. Recieves 3 when also including microarray test
#'
#' This function TDM normalizes via TDM::tdm_transform, the RNA seq data set using a
#' reference set obtained from the microarray train set.
#'
#' Microarray data are not modified
#'
#' After normalizing RNAseq data it concatenates it with train microarray
#' when training and with test microarray when testing.
#'
#' @param rna Rna seq data frame. Either train or test sets
#' @param microarray Microarray train data frame
#' @param test FALSE when rna is a train rna set, TRUE when rna is a test rna set
#' @param microarray Data frame corresponding to microarray test set. NULL when
#'  no microarray test set is available
#' @return A single data frame. When test = FALSE a data frame with qn rna data
#' and non modified microarray data. When test = TRUE a qn rna data frame either
#'  with or without the test microarray data
#' @export
tdm_double <-
  function(rna,
           microarray,
           test = FALSE,
           microarray_test = NULL) {
    stopifnot((is.data.frame(rna) |
                 tibble::is_tibble(rna)) &
                (is.data.frame(microarray) |
                   tibble::is_tibble(microarray)))

    stopifnot((all(sapply(rna, is.numeric))) |
                (all(sapply(
                  microarray, is.numeric
                ))))

    stopifnot(!any(is.na(rna)))
    stopifnot(!any(is.na(microarray)))

    if (any(colnames(rna) %in% colnames(microarray))) {
      stop("Some patients are shared between RNA and microarray sets")
    } else {
      print("Different RNA and Microarray patients")
    }

    rna <- tibble::rownames_to_column(rna, "gene")
    microarray <- tibble::rownames_to_column(microarray, "gene")

    if (all(rna$gene == microarray$gene)) {
      print("Genes in same order")
    } else {
      rna <- rna[match(microarray$gene, rna$gene), ]
    }

    rna <- data.table::as.data.table(rna)
    microarray <- data.table::as.data.table(microarray)

    stopifnot(data.table::is.data.table(rna),
              data.table::is.data.table(microarray))

    tdm_obj <- TDM::tdm_transform(
      target_data = rna,
      ref_data = microarray,
      negative = FALSE,
      filter_p = FALSE,
      inv_reference = TRUE,
      log_target = TRUE
    )

    tdm_obj <- as.data.frame(tdm_obj)

    if (!test) {
      tdm_comp <-
        tibble::column_to_rownames(as.data.frame(dplyr::left_join(
          as.data.frame(microarray), tdm_obj, by = "gene"
        )), "gene")
    } else if (test & (is.null(microarray_test) | !any(microarray_test))) {
      tdm_comp <-  tibble::column_to_rownames(as.data.frame(tdm_obj), "gene")

    } else if (test &
               any(!!microarray_test) && nrow(microarray_test) > 0) {
      tdm_comp <- conc_sets(tibble::column_to_rownames(as.data.frame(tdm_obj), "gene"),
                            as.data.frame(microarray_test))
    }

    print("tdm_double ended")
    return(tdm_comp)
  }

#' Nonparanormal normalization for 2 or 3 sets
#'
#' Receives 2 data frames with variables in rows, samples sin columns
#' and gene names as rownames. Recieves 3 when also including microarray test
#'
#' This function NPN normalizes the RNA seq and microarray data independently.
#'
#' After normalizing RNAseq data it concatenates it with the normalized train microarray
#' when training and with normalized test microarray when testing.
#'
#' @param rna Rna seq data frame. Either train or test sets
#' @param microarray Microarray train data frame
#' @param test FALSE when rna is a train rna set, TRUE when rna is a test rna set
#' @param microarray Data frame corresponding to microarray test set. NULL when
#'  no microarray test set is available
#' @return A single data frame. When test = FALSE a data frame with qn rna data
#' and non modified microarray data. When test = TRUE a qn rna data frame either
#'  with or without the test microarray data
#' @export
npn_double <-
  function(rna,
           microarray,
           test = FALSE,
           microarray_test = NULL) {
    stopifnot((is.data.frame(rna) |
                 tibble::is_tibble(rna)) &
                (is.data.frame(microarray) |
                   tibble::is_tibble(microarray)))

    stopifnot((all(sapply(rna, is.numeric))) |
                (all(sapply(
                  microarray, is.numeric
                ))))

    stopifnot(!any(is.na(rna)))
    stopifnot(!any(is.na(microarray)))

    if (any(colnames(rna) %in% colnames(microarray))) {
      stop("Some patients are shared between RNA and microarray sets")
    } else {
      print("Different RNA and Microarray patients")
    }

    npn_rna <- as.data.frame(npn_single(rna))

    if (!test) {
      npn_microarray <- as.data.frame(npn_single(microarray))
      npn <- conc_sets(rna = npn_rna, microarray = npn_microarray)
    } else if (test & (is.null(microarray_test) | !any(microarray_test))) {
      npn <- npn_rna
    } else if (test &
               any(!!microarray_test) && nrow(microarray_test) > 0) {
      npn_microarray <- as.data.frame(npn_single(microarray_test))
      npn <- conc_sets(rna = npn_rna, microarray = npn_microarray)
    }

    print("npn_double ended")
    return(npn)
  }

#' Z score normalization for 2 or 3 sets
#'
#' Receives 2 data frames with variables in rows, samples sin columns
#' and gene names as rownames. Recieves 3 when also including microarray test
#'
#' This function z score normalizes the RNA seq and microarray data independently.
#'
#' After normalizing RNAseq data it concatenates it with the normalized train microarray
#' when training and with normalized test microarray when testing.
#'
#' @param rna Rna seq data frame. Either train or test sets
#' @param microarray Microarray train data frame
#' @param test FALSE when rna is a train rna set, TRUE when rna is a test rna set
#' @param microarray Data frame corresponding to microarray test set. NULL when
#'  no microarray test set is available
#' @return A single data frame. When test = FALSE a data frame with qn rna data
#' and non modified microarray data. When test = TRUE a qn rna data frame either
#'  with or without the test microarray data
#' @export
z_score_double <-
  function(rna,
           microarray,
           test = FALSE,
           microarray_test = NULL) {
    stopifnot((is.data.frame(rna) |
                 tibble::is_tibble(rna)) &
                (is.data.frame(microarray) |
                   tibble::is_tibble(microarray)))

    stopifnot((all(sapply(rna, is.numeric))) |
                (all(sapply(
                  microarray, is.numeric
                ))))

    stopifnot(!any(is.na(rna)))
    stopifnot(!any(is.na(microarray)))

    if (any(colnames(rna) %in% colnames(microarray))) {
      stop("Some patients are shared between RNA and microarray sets")
    } else {
      print("Different RNA and Microarray patients")
    }

    z_rna <- as.data.frame(z_score(rna))

    if (!test) {
      z_microarray <- as.data.frame(z_score(microarray))
      conc <- conc_sets(z_rna, z_microarray)
    } else if (test & (is.null(microarray_test) | !any(microarray_test))) {
      conc <- z_rna
    } else if (test &
               any(!!microarray_test) && nrow(microarray_test) > 0) {
      z_microarray <- as.data.frame(z_score(microarray_test))
      conc <- conc_sets(z_rna, z_microarray)
    }

    print("z_score_double ended")
    return(conc)
  }

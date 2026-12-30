# Funtions to integrate the different normalization methods

#' Normalize the training sets
#'
#' Normalizes the train RNA and microarray data sets with QN, NPN,
#' TDM, Z score and no normalization.
#'
#' The following rules ensue:
#' QN: RNAseq data is normalized with a target obtained from microarray data,
#' microarray data is not modified.
#'
#' NPN: Both RNAseq and microarray data are independently NPN normalized
#' and then concatenated
#'
#' TDM: RNAseq data is normalized with microarray data as reference,
#' microarray data is not modified.
#'
#' Z score: Both RNAseq and microarray data are independently Z score normalized
#' and then concatenated
#'
#' No norm: No change is done to anyt of the sets and are directly concatenated
#'
#'
#' @param rna_norm Normalized RNA seq data frame. Used for all norm methods except TDM
#' @param rna_raw Raw counts RNA seq data frame, this is used for TDM normalization
#' @param microarray Microarray data frame
#' @param save How to save the result, options:
#' - "list" is the default
#' - "parquet" to save to parquet
#' - "both"
#' In case of save = "both" or "parquet" a directory named train will be created
#' @param directory Where to save the files in case of save = "parquet" or "both"
#' @param add_id ID to add to the names of the list elements or save file
#' @return Either a list when save = "list" or "both" or parquet files when
#' save = "parquet" or "both"
#' @export
norm_train <-
  function(rna_norm,
           rna_raw,
           microarray,
           save = "list",
           directory = "",
           add_id = "") {
    stopifnot((is.data.frame(rna_raw) |
                 tibble::is_tibble(rna_raw)) &
                (is.data.frame(rna_norm) |
                   tibble::is_tibble(rna_norm)) &
                (is.data.frame(microarray) |
                   tibble::is_tibble(microarray))
    )

    stopifnot(
      all(sapply(rna_raw, is.numeric)) |
        all(sapply(rna_norm, is.numeric)) |
        all(sapply(microarray, is.numeric))
    )
    stopifnot(all(nrow(rna_norm) == nrow(rna_raw)))
    stopifnot(all(ncol(rna_norm) == ncol(rna_raw)))

    stopifnot(!any(is.na(rna_norm)))
    stopifnot(!any(is.na(rna_raw)))
    stopifnot(!any(is.na(microarray)))

    if (any(colnames(rna_norm) %in% colnames(microarray)) |
        any(colnames(rna_raw) %in% colnames(microarray))
        ) {
      stop("Some patients are shared between RNA and microarray sets")
    } else {
      print("Different RNA and Microarray patients")
    }

    if (ncol(rna_norm) == 0 | ncol(microarray) == 0) {
      if(ncol(rna_norm) == 0){
        obj <- microarray
        obj_dtm <- microarray
      }else if(ncol(microarray) == 0){
        obj <- rna_norm
        obj_dtm <- rna_raw
      }

      obj <- as.data.frame(obj)
      obj_dtm <- as.data.frame(obj_dtm)

      print("start single")
      qn_norm  <- single_qn(obj)
      tdm      <- leave_single(obj_dtm)
      npn_norm <- npn_single(obj)
      z_norm   <- z_score_single(obj)
      no_norm  <- leave_single(obj)

      pair <- "single"
    } else {
      print("start double")

      qn_norm  <- double_qn(rna = rna_norm, microarray = microarray)
      tdm      <- tdm_double(rna = rna_raw, microarray = microarray)
      npn_norm <- npn_double(rna = rna_norm, microarray = microarray)
      z_norm   <- z_score_double(rna = rna_norm, microarray = microarray)
      no_norm  <- conc_sets(rna = rna_norm, microarray = microarray)
      pair <- "double"
    }

    res_list_train <- save_function(
      qn_norm = qn_norm,
      tdm = tdm,
      npn_norm = npn_norm,
      z_norm = z_norm,
      no_norm = no_norm,
      save = save,
      split = "train",
      directory = directory,
      add_id = paste0(pair, "_", add_id)
    )
    print(pair)
    return(res_list_train)
  }

#' Normalize the test sets
#'
#' Normalizes the test RNA and microarray data sets with QN, NPN,
#' TDM, Z score and no normalization.
#'
#' The following rules ensue:
#' QN: test RNAseq data is normalized with a target obtained from
#' microarray train data. Microarray test data is not modified.
#' Then test QN normalized RNAseq and test microarray data are concatenated
#'
#' NPN: Both RNAseq and microarray test data are independently NPN normalized
#' and then concatenated
#'
#' TDM: RNAseq data is normalized with microarray data as reference,
#' microarray test data is not modified. Then TDM normalized RNAseq data and
#' microarray test data are concatenated
#'
#' Z score: Both RNAseq and microarray test data are independently Z score
#'  normalized and then concatenated
#'
#' No norm: No change is done to anyt of the sets and are directly concatenated
#'
#' When no microarray test data is supplied the same applies but without
#' coincatenating
#' When no RNAseq test data is given microarray data is not modified except for
#' Z score and NPN
#'
#'
#' @param rna_norm Normalized RNA seq data frame. Used for all norm methods except TDM
#' @param rna_raw Raw counts RNA seq data frame, this is used for TDM normalization
#' @param microarray Microarray test data frame
#' @param microarray_ref Train microarray data that is used as reference in TDM and QN
#' @param save How to save the result, options:
#' - "list" is the default
#' - "parquet" to save to parquet
#' - "both"
#' In case of save = "both" or "parquet" a directory named train will be created
#' @param directory Where to save the files in case of save = "parquet" or "both"
#' @param add_id ID to add to the names of the list elements or save file
#' @return Either a list when save = "list" or "both" or parquet files when
#' save = "parquet" or "both"
#' @export
norm_test <-
  function(rna_norm = NULL,
           rna_raw = NULL,
           microarray = NULL,
           microarray_ref,
           save = "list",
           directory = "",
           add_id = "") {

    stopifnot(!(is.null(rna_norm) & !is.null(rna_raw)))

    if ((ncol(rna_norm) == 0 & !is.null(rna_norm))) {
      rna_norm <- NULL
      rna_raw <- NULL
    }else if(is.null(microarray)){

    }else if (ncol(microarray) == 0 & !is.null(microarray)) {
      microarray <- NULL
    }

    stopifnot(!(is.null(rna_raw) & is.null(microarray)) | !(is.null(rna_norm) & is.null(microarray)))

    stopifnot(is.data.frame(microarray_ref) |
                tibble::is_tibble(microarray_ref))

    stopifnot(all(sapply(microarray_ref, is.numeric)))

    stopifnot(!any(is.na(rna_raw)))
    stopifnot(!any(is.na(rna_norm)))
    stopifnot(!any(is.na(microarray)))
    stopifnot(!any(is.na(microarray_ref)))

    if (is.null(rna_norm) & is.null(rna_raw)) {
      print("No RNA test samples")
      stopifnot((
        is.data.frame(microarray) |
          tibble::is_tibble(microarray)
      ))
      stopifnot(all(sapply(microarray, is.numeric)))

      qn_norm  <- single_qn(microarray)
      tdm      <- leave_single(microarray)
      npn_norm <- npn_single(microarray)
      z_norm   <- z_score_single(microarray)
      no_norm  <- leave_single(microarray)

      pair <- "single"

    } else if (is.null(microarray) & ncol(microarray_ref) > 0) {
      print("No Microarray test samples")
      stopifnot((is.data.frame(rna_raw) |
                   tibble::is_tibble(rna_raw)))
      stopifnot((is.data.frame(rna_norm) |
                   tibble::is_tibble(rna_norm)))
      stopifnot(all(sapply(rna_raw, is.numeric)))
      stopifnot(all(sapply(rna_norm, is.numeric)))

      qn_norm  <- double_qn(
        rna = rna_norm,
        microarray = microarray_ref,
        test = TRUE,
        microarray_test = FALSE
      )
      tdm      <- tdm_double(
        rna = rna_raw,
        microarray = microarray_ref,
        test = TRUE,
        microarray_test = FALSE
      )
      npn_norm <- npn_double(
        rna = rna_norm,
        microarray = microarray_ref,
        test = TRUE,
        microarray_test = FALSE
      )
      z_norm   <- z_score_double(
        rna = rna_norm,
        microarray = microarray_ref,
        test = TRUE,
        microarray_test = FALSE
      )
      no_norm  <- leave_single(rna_norm)

      pair <- "single"

    }else if(ncol(microarray_ref) == 0) {
      print("No Microarray train samples, normalizing test rna without reference")
      qn_norm  <- single_qn(rna_norm)
      tdm      <- leave_single(rna_raw)
      npn_norm <- npn_single(rna_norm)
      z_norm   <- z_score_single(rna_norm)
      no_norm  <- leave_single(rna_norm)

      pair <- "single"

    }else {
      print("Normalizing rna and conc with mircoarray")
      qn_norm  <- double_qn(
        rna = rna_norm,
        microarray = microarray_ref,
        test = TRUE,
        microarray_test = microarray
      )
      tdm      <- tdm_double(
        rna = rna_raw,
        microarray = microarray_ref,
        test = TRUE,
        microarray_test = microarray
      )
      npn_norm <- npn_double(
        rna = rna_norm,
        microarray = microarray_ref,
        test = TRUE,
        microarray_test = microarray
      )
      z_norm   <- z_score_double(
        rna = rna_norm,
        microarray = microarray_ref,
        test = TRUE,
        microarray_test = microarray
      )
      no_norm  <- conc_sets(
        rna = rna_norm,
        microarray = microarray
      )

      pair <- "double"
    }

    res_list_test <- save_function(
      qn_norm = qn_norm,
      tdm_norm = tdm,
      npn_norm = npn_norm,
      z_norm = z_norm,
      no_norm = no_norm,
      save = save,
      split = "test",
      directory = directory,
      add_id = paste0(pair, "_", add_id)
    )

    return(res_list_test)
  }

#' Normalize both the train and the test sets
#'
#' Normalizes the train and test RNA and microarray data sets with QN, NPN,
#' TDM, Z score and no normalization.
#'
#' The following rules ensue:
#' QN: train and test RNAseq data are both independently normalized with a
#' target obtained from microarray train data. Microarray train and test data
#' is not modified. Then train QN normalized RNAseq and train microarray data
#' are concatenated. Test RNA seq and test microarray data are concatenated
#'
#' NPN: Both RNAseq and microarray data are independently NPN normalized
#' and then concatenated according to its classifier as train or test set
#'
#' TDM: Both RNAseq train and test data are normalized independently with train
#' microarray data as reference. Microarray train and test data are not modified.
#' Then TDM train normalized RNAseq data and train microarray data are concatenated.
#' The same concatenation is applied to test data
#'
#' Z score: All RNAseq and microarray data are independently Z score
#'  normalized and then concatenated according to its label as train or test
#'
#' No norm: No change is done to any of the sets and are directly concatenated
#' according to the klabel as train or test
#'
#' When no microarray test data is supplied the same applies to the test set
#'  but without concatenating the test set to anything
#' When no RNAseq test data is given microarray data is not modified except for
#' Z score and NPN
#'
#'
#' @param rna_train Train normalized RNA seq data frame. Used for all norm methods except TDM
#' @param rna_train_raw Train raw counts RNA seq data frame, this is used for TDM normalization
#' @param rna_test Normalized test RNA seq data frame. Used for all norm methods except TDM
#' @param rna_test_raw Raw test counts RNA seq data frame, this is used for TDM normalization
#' @param microarray_test Microarray test data frame
#' @param microarray_train Train microarray data that is used as reference in TDM and QN
#' @param save How to save the result, options:
#' - "list" is the default
#' - "parquet" to save to parquet
#' - "both"
#' In case of save = "both" or "parquet" a directory named train will be created
#' @param directory Where to save the files in case of save = "parquet" or "both"
#' @param add_id ID to add to the names of the list elements or save file
#' @return Either a list when save = "list" or "both" or parquet files when
#' save = "parquet" or "both"
#' @export
norm_both <-
  function(rna_train,
           rna_train_raw,
           microarray_train,
           rna_test = NULL,
           rna_test_raw = NULL,
           microarray_test = NULL,
           save = "list",
           directory = "",
           add_id = "") {
    print("Train")
    res_norm_train <- norm_train(
      rna_norm = rna_train,
      rna_raw = rna_train_raw,
      microarray = microarray_train,
      save = save,
      directory = directory,
      add_id = add_id
    )

    print("Test")

    res_norm_test <- norm_test(
      rna_norm = rna_test,
      rna_raw = rna_test_raw,
      microarray = microarray_test,
      microarray_ref = microarray_train,
      save = save,
      directory = directory,
      add_id = add_id
    )

    list(train = res_norm_train, test = res_norm_test)
  }


#' @export
norm_both_grid <-
  function(rna_train_norm,
           rna_train_raw,
           microarray_train,
           rna_test_norm,
           rna_test_raw,
           microarray_test,
           train_grid,
           test_grid,
           save = "list",
           directory = ""
  ) {

    stopifnot(length(train_grid) == length(test_grid))
    n <- length(train_grid)
    lapply(1:n, function(i) {
      curr_tr_id <- train_grid[[i]]
      curr_te_id <- test_grid[[i]]

      pcnt <- round((i - 1)/(n - 1), digits = 2)

      print(pcnt)

      rna_seq_raw_train <- rna_train_raw[, colnames(rna_train_raw) %in% curr_tr_id]
      rna_seq_norm_train <- rna_train_norm[, colnames(rna_train_norm) %in% curr_tr_id]
      rna_seq_raw_test <- rna_test_raw[, colnames(rna_test_raw) %in% curr_te_id]
      rna_seq_norm_test <- rna_test_norm[, colnames(rna_test_norm) %in% curr_te_id]

      microarray_train <- microarray_train[, !colnames(microarray_train) %in% c(curr_tr_id, curr_te_id)]
      microarray_test <- microarray_test[, !colnames(microarray_test) %in% c(curr_te_id, curr_tr_id)]

      stopifnot(!any(colnames(rna_seq_raw_train) %in% colnames(rna_seq_raw_test)))
      stopifnot(!any(colnames(rna_seq_raw_train) %in% colnames(microarray_train)))
      stopifnot(!any(colnames(rna_seq_norm_train) %in% colnames(rna_seq_norm_test)))
      stopifnot(!any(colnames(rna_seq_norm_train) %in% colnames(microarray_train)))
      stopifnot(!any(colnames(microarray_train) %in% colnames(microarray_test)))
      stopifnot(!any(colnames(microarray_train) %in% colnames(rna_seq_raw_train)))
      stopifnot(!any(colnames(microarray_train) %in% colnames(rna_seq_norm_train)))

      norm_both(
        rna_train = rna_seq_norm_train,
        rna_train_raw = rna_seq_raw_train,
        microarray_train = microarray_train,
        rna_test = rna_seq_norm_test,
        rna_test_raw = rna_seq_raw_test,
        microarray_test = microarray_test,
        save = save,
        directory = directory,
        add_id = i
      )
    })
  }

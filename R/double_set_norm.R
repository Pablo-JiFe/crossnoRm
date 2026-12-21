# Normalization functions for when normalizing double sets


#' @export
conc_sets <-
  function(rna, microarray) {

    stopifnot((is.data.frame(rna) |
                 tibble::is_tibble(rna)) &
                (is.data.frame(microarray) | tibble::is_tibble(microarray)))

    stopifnot((all(sapply(rna, is.numeric))) |
                (all(sapply(
                  microarray, is.numeric
                ))))

    stopifnot(!any(is.na(rna)))
    stopifnot(!any(is.na(microarray)))

    if (any(colnames(rna) %in% colnames(microarray)) |
        any(colnames(microarray)[!colnames(microarray) %in% colnames(rna)])) {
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


#' @export
double_qn <-
  function(rna, microarray, test = FALSE, microarray_test = NULL, na.rm = TRUE) {

    stopifnot((is.data.frame(rna) |
                 tibble::is_tibble(rna)) &
                (is.data.frame(microarray) | tibble::is_tibble(microarray)))

    stopifnot((all(sapply(rna, is.numeric))) |
                (all(sapply(
                  microarray, is.numeric
                ))))

    stopifnot(!any(is.na(rna)))
    stopifnot(!any(is.na(microarray)))

    if (any(colnames(rna) %in% colnames(microarray)) |
        any(colnames(microarray)[!colnames(microarray) %in% colnames(rna)])) {
      stop("Some patients are shared between RNA and microarray sets")
    } else {
      print("Different RNA and Microarray patients")
    }

    reference <-
      single_qn(
        data = microarray,
        na.rm = na.rm
      )

    rna_matrix <- as.matrix(rna)

    if (all(rownames(as.data.frame(rna_matrix)) == rownames(as.data.frame(reference)))) {
      print("Genes in same order")
    } else {
      rna_matrix <- rna_matrix[match(rownames(as.data.frame(reference)), rownames(rna_matrix)), , drop = FALSE]
      rna_matrix <- as.matrix(rna_matrix)
    }

    QN_rna_matrix <- preprocessCore::normalize.quantiles.use.target(x = rna_matrix, target = reference)
    dimnames(QN_rna_matrix) <- dimnames(rna_matrix)

    if (!test) {
      qn_normalized <-
        tibble::column_to_rownames(
          dplyr::left_join(
            tibble::rownames_to_column(as.data.frame(QN_rna_matrix), "gene_name"),
            tibble::rownames_to_column(as.data.frame(reference), "gene_name"),
            by = "gene_name"
          ),
          "gene_name"
        )
    } else if (test & is.null(microarray_test)) {
      qn_normalized <- as.data.frame(QN_rna_matrix)
    } else if (test & !is.null(microarray_test) && nrow(microarray_test) > 0) {
      qn_normalized <- conc_sets(QN_rna_matrix, microarray_test)
    }

    print("double_qn ended")
    return(qn_normalized)
  }


#' @export
tdm_double <-
  function(rna, microarray, test = FALSE, microarray_test = NULL) {

    stopifnot((is.data.frame(rna) |
                 tibble::is_tibble(rna)) &
                (is.data.frame(microarray) | tibble::is_tibble(microarray)))

    stopifnot((all(sapply(rna, is.numeric))) |
                (all(sapply(
                  microarray, is.numeric
                ))))

    stopifnot(!any(is.na(rna)))
    stopifnot(!any(is.na(microarray)))

    if (any(colnames(rna) %in% colnames(microarray)) |
        any(colnames(microarray)[!colnames(microarray) %in% colnames(rna)])) {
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

    tdm_obj <- tdm::tdm_transform(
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
        tibble::column_to_rownames(
          as.data.frame(dplyr::left_join(as.data.frame(microarray), tdm_obj, by = "gene")),
          "gene"
        )
    } else if (test & is.null(microarray_test)) {
      tdm_comp <- tdm_obj
    } else if (test & !is.null(microarray_test) && nrow(microarray_test) > 0) {
      tdm_comp <- conc_sets(tdm_obj, microarray_test)
    }

    print("tdm_double ended")
    return(tdm_comp)
  }


#' @export
npn_double <-
  function(rna, microarray, test = FALSE, microarray_test = NULL) {

    stopifnot((is.data.frame(rna) |
                 tibble::is_tibble(rna)) &
                (is.data.frame(microarray) | tibble::is_tibble(microarray)))

    stopifnot((all(sapply(rna, is.numeric))) |
                (all(sapply(
                  microarray, is.numeric
                ))))

    stopifnot(!any(is.na(rna)))
    stopifnot(!any(is.na(microarray)))

    if (any(colnames(rna) %in% colnames(microarray)) |
        any(colnames(microarray)[!colnames(microarray) %in% colnames(rna)])) {
      stop("Some patients are shared between RNA and microarray sets")
    } else {
      print("Different RNA and Microarray patients")
    }

    npn_rna <- npn_single(rna)

    if (!test) {
      npn_microarray <- npn_single(microarray)
      npn <- conc_sets(
        rna = npn_rna,
        microarray = npn_microarray
      )
    } else if (test & is.null(microarray_test)) {
      npn <- npn_rna
    } else if (test & !is.null(microarray_test) && nrow(microarray_test) > 0) {
      npn_microarray <- npn_single(microarray_test)
      npn <- conc_sets(
        rna = npn_rna,
        microarray = npn_microarray
      )
    }

    print("npn_double ended")
    return(npn)
  }


#' @export
z_score_double <-
  function(rna, microarray, test = FALSE, microarray_test = NULL) {

    stopifnot((is.data.frame(rna) |
                 tibble::is_tibble(rna)) &
                (is.data.frame(microarray) | tibble::is_tibble(microarray)))

    stopifnot((all(sapply(rna, is.numeric))) |
                (all(sapply(
                  microarray, is.numeric
                ))))

    stopifnot(!any(is.na(rna)))
    stopifnot(!any(is.na(microarray)))

    if (any(colnames(rna) %in% colnames(microarray)) |
        any(colnames(microarray)[!colnames(microarray) %in% colnames(rna)])) {
      stop("Some patients are shared between RNA and microarray sets")
    } else {
      print("Different RNA and Microarray patients")
    }

    z_rna <- as.data.frame(z_score(rna))

    if (!test) {
      z_microarray <- as.data.frame(z_score(microarray))
      conc <- conc_sets(z_rna, z_microarray)
    } else if (test & is.null(microarray_test)) {
      conc <- z_rna
    } else if (test & !is.null(microarray_test) && nrow(microarray_test) > 0) {
      z_microarray <- as.data.frame(z_score(microarray_test))
      conc <- conc_sets(z_rna, z_microarray)
    }

    print("z_score_double ended")
    return(conc)
  }

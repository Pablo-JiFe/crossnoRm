
#' @export
dist_comp <-
  function(rna_list,
           microarray,
           microarray_ref,
           train_grid,
           test_grid,
           add_id) {
    stopifnot(is.list(rna_list))

    n_of_norm_meth <- length(rna_list)

    stopifnot(length(train_grid) == length(test_grid))
    n <- length(train_grid)

    lapply(1:n, function(e) {
      curr_tr_id <- train_grid[[e]]
      curr_te_id <- test_grid[[e]]


      microarray_train <- microarray_ref[, !colnames(microarray_ref) %in% c(curr_tr_id, curr_te_id)]
      microarray_test <- microarray[, colnames(microarray) %in% curr_te_id]

      stopifnot(!any(
        colnames(rna_seq_norm_train) %in% colnames(microarray_train)
      ))
      stopifnot(!any(
        colnames(microarray_train) %in% colnames(microarray_test)
      ))
      stopifnot(!any(
        colnames(microarray_train) %in% colnames(rna_seq_norm_train)
      ))

      run_id <- e


      micro_norm <- norm_test(
        rna_norm = microarray_test,
        rna_raw = microarray_test,
        microarray = NULL,
        microarray_ref = microarray_train,
        save = "list",
        directory = "",
        add_id = paste0(add_id, "_", run_id)
      )


      rna_n <-
        lapply(1:n_of_norm_meth, function(i) {
          rna <- rna_list[[i]]

          rna_seq_norm_test <- rna[, colnames(rna) %in% curr_te_id]


          stopifnot(!any(
            colnames(rna_seq_norm_train) %in% colnames(microarray_train)
          ))
          stopifnot(!any(
            colnames(microarray_train) %in% colnames(microarray_test)
          ))
          stopifnot(!any(
            colnames(microarray_train) %in% colnames(rna_seq_norm_train)
          ))

          run_id <- paste0(e, "_", i)


          rna_norm <- norm_test(
            rna_norm = rna_seq_norm_test,
            rna_raw = rna_seq_norm_test,
            microarray = NULL,
            microarray_ref = microarray_train,
            save = "list",
            directory = "",
            add_id = paste0(add_id, "_", run_id)
          )
        })

      sapply(1:5, function(a) {
        if (substr(
          start = stringr::str_length(names(rna_n[a])) - 2,
          stop = stringr::str_length(names(rna_n[a])),
          names(rna_n[a])
        ) == "tdm") {
          next

        }

        stopifnot(names(rna_n[a]) == names(micro_norm[a]))

        test <- names(rna_n[a])

        rna <- rna_n[[a]]
        micro <- micro_norm[[a]]

        dim_org <- micro
        dim_org_rna <- rna


        if (rownames(rna) == rownames(micro)) {

        } else{
          rna <- rna[match(rownames(micro), rownames(rna)), ]

          stopifelse(dim(rna) == dim_org_rna)
        }

        rna_long <- tidyr::pivot_longer(
          rna,
          cols = dplyr::all_of(colnames(rna)),
          names_to = "names",
          values_to = "value"
        )

        micro_long <- tidyr::pivot_longer(
          micro,
          cols = dplyr::all_of(colnames(micro)),
          names_to = "names",
          values_to = "value"
        )

        df <-
          data.frame(
            pcnt = e,
            rna_norm = i,
            cross_norm = a,
            w = waddR::wasserstein_metric(rna_long$value, micro_long$value, p = 2)

          )

        return(df)

      })
    })
  }

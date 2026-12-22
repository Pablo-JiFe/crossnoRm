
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

      print(paste("Starting", (e - 1)/(n - 1), "%"))

      curr_tr_id <- train_grid[[e]]
      curr_te_id <- test_grid[[e]]

      if(length(curr_tr_id) == 0 | (length(curr_tr_id) == length(train_grid[[length(train_grid)]]))){
        return(NULL)
        print("0 or 100%, skipping")
      }

      microarray_train <- microarray_ref[, !colnames(microarray_ref) %in% c(curr_tr_id, curr_te_id)]
      microarray_test <- microarray[, colnames(microarray) %in% curr_te_id]

      micro_org <- tidyr::pivot_longer(
        microarray_train,
        cols = dplyr::all_of(colnames(microarray_train)),
        names_to = "names",
        values_to = "value"
      )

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

      print("microarray done")
      rna_n <-
        lapply(1:n_of_norm_meth, function(i) {
          rna <- rna_list[[i]]

          rna_seq_norm_test <- rna[, colnames(rna) %in% curr_te_id]

          message(paste0("GRID ", e, " Meth ", i ))


          rna_norm <- norm_test(
            rna_norm = rna_seq_norm_test,
            rna_raw = rna_seq_norm_test,
            microarray = NULL,
            microarray_ref = microarray_train,
            save = "list",
            directory = "",
            add_id = paste0(add_id, "_", run_id)
          )


      sapply(1:5, function(a) {

        stopifnot(all(names(rna_norm[a]) == names(micro_norm[a])))

        rna <- rna_norm[[a]]

        rna <- as.data.frame(rna)

        micro <- micro_norm[[a]]

        micro <- as.data.frame(micro)

        dim_org <- micro
        dim_org_rna <- rna


        if (all(rownames(rna) == rownames(micro))) {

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

        print(any(is.na(rna_long$value)))

        micro_long <- tidyr::pivot_longer(
          micro,
          cols = dplyr::all_of(colnames(micro)),
          names_to = "names",
          values_to = "value"
        )

        print(any(is.na(micro_long$value)))

        gc()
        print(paste0(e,i,a))

        df <-
          data.frame(
            pcnt = (e - 1)/(n - 1),
            rna_norm = names(rna_list[i]),
            cross_norm = names(rna_norm[a]),
            w = waddR::wasserstein_metric(rna_long$value, micro_long$value, p = 2),
            w_org = waddR::wasserstein_metric(rna_long$value, micro_org$value, p = 2)

          )

        return(df)

      })

      })
    })
  }

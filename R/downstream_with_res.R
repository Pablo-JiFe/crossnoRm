extract_file_name <- function(tokens, grid_chr, names) {
  obj_search <- stringr::str_flatten(paste0(tokens, sep = "|"))

  obj_search <- substr(start = 1,
                       stop = stringr::str_length(obj_search) - 1,
                       obj_search)

  obj_no_search <- setdiff(unlist(grid_chr), tokens)

  obj_no_search <- stringr::str_flatten(paste0(obj_no_search, sep = "|"))

  obj_no_search <- substr(start = 1,
                          stop = stringr::str_length(obj_no_search) - 1,
                          obj_no_search)

  obj_no_search <- paste0("^(?!.*(?:", obj_no_search, ")).*$")

  return(stringr::str_subset(
    stringr::str_subset(names, stringr::regex(obj_no_search, ignore_case = TRUE)) ,
    stringr::regex(obj_search , ignore_case = TRUE)
  ))
}


#' @export
ranked_downstream <-
  function(metadata,
           files = FALSE,
           train_ids,
           test_ids,
           train_grid,
           test_grid,
           file_names = NULL,
           files_dir = "",
           col_event,
           col_time,
           class,
           ...) {
    if (!is.null(files) & is.null(file_names)) {
      stop("Missing file names")
    } else if (is.null(files) & !is.null(file_names)) {
      stop("Files is false change files = TRUE")
    }

    files <- file.path(sub("/+$", "", files_dir), file_names)

    names(files) <- files

    pcnt_grid <- seq_along(train_grid)

    grid <- expand.grid(
      AE = "BVAE",
      act = c("GELU", "RELU"),
      norm = c("qn", "npn"),
      pcnt = pcnt_grid
    )

    grid_chr <-
      dplyr::mutate(grid, dplyr::across(where(is.factor), as.character))

    print(grid)

    down <-
      purrr::pmap_dfr(grid_chr, function(...) {
        i <- list(...)
        unlist_i <- unlist(i)

        idx <- extract_file_name(unlist(i), grid_chr = grid_chr, names = files)

        selected_files <- files[idx]

        print(selected_files)

        counts_train <- arrow::read_parquet(selected_files)

        if (length(counts_train$sampleID) > 0) {
          counts_train <-  tibble::column_to_rownames(counts_train, "sampleID")
        }

        true_pcnt <- (i$pcnt - 1) / (length(train_grid) - 1)

        print(true_pcnt)

        down <-
          dplyr::mutate(
            downstream_all(
              metadata = metadata,
              counts = counts_train,
              train_ids = train_ids,
              test_ids = test_ids,
              rna_train_ids = train_grid[[i$pcnt]],
              rna_test_ids = test_grid[[i$pcnt]],
              pcnt = true_pcnt,
              class = class,
              col_event = col_event,
              col_time = col_time
            ),!!!i,
            pcnt = true_pcnt
          )

      })


    group_cols <- setdiff(c(names(i), "test"), "pcnt")

    down_ph_filtered <- dplyr::filter(down, .data$test == "ph", !.data$pcnt %in% c(0, 1))
    down_ph_grouped <- dplyr::group_by(down_ph_filtered, dplyr::pick(dplyr::all_of(group_cols)))
    down_ph <- dplyr::summarise(
      down_ph_grouped,
      value = sum(.data$value > 0.05),
      calc = "sum",
      .groups = "drop"
    )

    metric_tests <- c(
      "c_index",
      "accuracy",
      "correct_PAM50_sim",
      "cumVar_PC1PC2_test",
      "n_sig_pc_tr",
      "roc_auc"
    )

    down_metrics_filtered <- dplyr::filter(down, !.data$pcnt %in% c(0, 1), .data$test %in% metric_tests)
    down_metrics_grouped <- dplyr::group_by(down_metrics_filtered, dplyr::pick(dplyr::all_of(group_cols)))
    down_metrics <- dplyr::summarise(
      down_metrics_grouped,
      value = stats::median(.data$value),
      calc = "median",
      .groups = "drop"
    )

    metrics <- dplyr::bind_rows(down_metrics, down_ph)

    down_metrics_rank <-
      dplyr::mutate(dplyr::group_by(metrics, test),
                    rank_v = rank(value),
                    .groups = "drop")


    list(res_full = down,
         res_mix = metrics,
         ranked = down_metrics_rank)

  }

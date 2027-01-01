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
      ...,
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


    down <-
      dplyr::mutate(down$comp_res, name = do.call(paste, c(dplyr::pick(
        setdiff(colnames(grid), "pcnt")
      ))))

    down_lim <- dplyr::filter(down, pcnt %in% c(0, 1))

    down_rest <- dplyr::filter(down, !pcnt %in% c(0, 1))

    down_rest_for_score <- dplyr::filter(down_rest, !overall == "SVM_plat")

    down_rest_for_pen <- dplyr::filter(down_rest, overall == "SVM_plat")


    down_rest_for_score_sum <- dplyr::ungroup(dplyr::summarize(
      dplyr::group_by(down_rest_for_score, test, dplyr::pick(setdiff(
        colnames(grid), "pcnt"
      ))),
      mean_v = mean(value),
      sum_val = sum(value > 0.05)
    ))

    down_ranked <-
      dplyr::select(
        dplyr::mutate(
          dplyr::group_by(down_rest_for_score_sum, test)
          ,
          rank_val = rank(mean_v),
          rank_ph = rank(sum_val),
          rank_tot = ifelse(test == "ph", rank_ph, rank_val)
        ),
        -c(rank_val, rank_ph, sum_val)
      )

    youden <- dplyr::filter(dplyr::ungroup(down_rest_for_pen), test %in% "youden_j")

    pen <-
      dplyr::select(dplyr::rename(dplyr::ungroup(
        dplyr::summarize(
          dplyr::mutate(dplyr::group_by(youden, test, dplyr::pick(
            setdiff(colnames(grid), "pcnt")
          )), pen = (1 - value)^2),
          penal =  median(pen),
          min_p = min(pen),
          max_p = max(pen)

        )
      ), sum_rank = penal), -test)

    pcnt_bad_plat_disc <- youden[youden$value < 0.5, colnames(youden) %in% c("pcnt", "name")]


    non_pen_rank <-
      dplyr::summarise(dplyr::group_by(down_ranked, dplyr::pick(setdiff(
        colnames(grid), "pcnt"
      ))),
      sum_rank = sum(rank_tot))



    penalized_score <-
      dplyr::summarise(dplyr::group_by(dplyr::ungroup(dplyr::bind_rows(non_pen_rank, pen)), dplyr::pick(setdiff(
        colnames(grid), "pcnt"
      ))),
      pen_sc = prod(sum_rank))


    final_list <- list(comp_res = down, non_pen_score = non_pen_rank, penalty = pen, pcnt_bad_plat_disc = pcnt_bad_plat_disc, penalized_score = penalized_score)

    return(final_list)

  }

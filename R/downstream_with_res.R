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

    return(down)

  }

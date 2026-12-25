save_function <- function(qn_norm,
                          tdm_norm,
                          npn_norm,
                          z_norm,
                          no_norm,
                          save = c("list", "parquet", "both"),
                          split = "",
                          directory = "",
                          add_id = "") {
  save <- match.arg(save)

  datasets <- list(
    qn  = qn_norm,
    tdm = tdm_norm,
    npn = npn_norm,
    z   = z_norm,
    no  = no_norm
  )

  parts <- list(
    names(datasets),
    if (nzchar(add_id)) add_id else NULL,
    if (nzchar(split)) split else NULL
  )
  parts <- Filter(Negate(is.null), parts)
  base_names <- do.call(paste, c(parts, list(sep = "_")))

  res_list <- stats::setNames(datasets, base_names)

  if (save %in% c("parquet", "both")) {
    if (!nzchar(directory)) {
      stop("`directory` must be non-empty when `save` is 'parquet' or 'both'.", call. = FALSE)
    }

    dir_clean <- if (nzchar(split)) {
      file.path(sub("/+$", "", directory), split)
    } else {
      sub("/+$", "", directory)
    }

    if (!dir.exists(dir_clean)) {
      dir.create(dir_clean, recursive = TRUE)
    }

    for (i in seq_along(datasets)) {
      out_path <- file.path(dir_clean, paste0(base_names[[i]], ".parquet"))
      arrow::write_parquet(tibble::rownames_to_column(as.data.frame(datasets[[i]]), "gene_name"), out_path)
    }

    if (save == "parquet") {
      return(invisible("Done"))
    }
  }

  res_list
}

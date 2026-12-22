save_function <- function(qn_norm,
                          tdm_norm,
                          npn_norm,
                          z_norm,
                          no_norm,
                          save = c("list", "parquet", "both"),
                          split = "train",
                          directory = "",
                          add_id = "") {
  save <- match.arg(save)


  suffix <- if (nzchar(add_id)) paste0("_", add_id) else ""

  res_list <- list(
    qn_norm  = qn_norm,
    tdm_norm = tdm_norm,
    npn_norm = npn_norm,
    z_norm   = z_norm,
    no_norm  = no_norm
  )
  names(res_list) <- paste0(add_id, if (nzchar(add_id)) "_" else "", names(res_list))

  if (save %in% c("parquet", "both")) {
    if (!nzchar(directory)) {
      stop("`directory` must be non-empty when `save` is 'parquet' or 'both'.", call. = FALSE)
    }

    dir_clean <- paste0(sub("/+$", "", directory), "/", split)
    datasets <- list(
      qn  = qn_norm,
      tdm = tdm_norm,
      npn = npn_norm,
      z   = z_norm,
      no  = no_norm
    )

    if (dir.exists(dir_clean)) {
      paste0(split, " directory already exists")
    } else{
      dir.create(dir_clean)
    }

    for (nm in names(datasets)) {
      out_path <- file.path(dir_clean, paste0(nm, "_", split, suffix, ".parquet"))
      print(as.data.frame(datasets[[nm]]))
      arrow::write_parquet(as.data.frame(datasets[[nm]]), out_path)
    }

    if (save == "parquet") {
      return("Done")
    }
  }

  res_list
}

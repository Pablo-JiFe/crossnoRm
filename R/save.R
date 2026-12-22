# Function to either save results inot lists or to parquet

save_function <-
  function(qn_norm,
           tdm_norm,
           npn_norm,
           z_norm,
           no_norm,
           save = "list",
           directory = "",
           add_id = "") {
    if (substr(
      start = stringr::str_length(directory),
      stop = stringr::str_length(directory),
      directory
    ) == "/") {

    } else{
      directory <- paste0(directory, "/")
    }


    if (save == "list") {
      res_list <- list(qn_norm = qn_norm, tdm_norm = tdm_norm, npn_norm = npn_norm, z_norm = z_norm, no_norm = no_norm)
      names(res_list) <- paste0(add_id, c("_qn", "_tdm", "_npn", "_z", "_no"))

    } else if (save == "parquet") {
      add_id <- paste0("_", add_id)
      arrow::write_parquet(qn_norm , paste0(directory, "qn_train", add_id, ".parquet"))
      arrow::write_parquet(tdm     , paste0(directory, "tdm_train", add_id, ".parquet"))
      arrow::write_parquet(npn_norm,
                           paste0(directory, "npn_train", add_id, ".parquet"))
      arrow::write_parquet(z_norm  , paste0(directory, "z_train", add_id, ".parquet"))
      arrow::write_parquet(no_norm , paste0(directory, "no_train", add_id, ".parquet"))
      res_list <- "Done"
    } else if (save == "both") {
      add_id <- paste0("_", add_id)
      arrow::write_parquet(qn_norm , paste0(directory, "qn_test", add_id, ".parquet"))
      arrow::write_parquet(tdm     , paste0(directory, "tdm_test", add_id, ".parquet"))
      arrow::write_parquet(npn_norm,
                           paste0(directory, "npn_test", add_id, ".parquet"))
      arrow::write_parquet(z_norm  , paste0(directory, "z_test", add_id, ".parquet"))
      arrow::write_parquet(no_norm , paste0(directory, "no_test", add_id, ".parquet"))

      res_list <- list(qn_norm = qn_norm, tdm_norm = tdm_norm, npn_norm = npn_norm, z_norm = z_norm, no_norm = no_norm)
      names(res_list) <- paste0(add_id, c("_qn", "_tdm", "_npn", "_z", "_no"))
    }
  }

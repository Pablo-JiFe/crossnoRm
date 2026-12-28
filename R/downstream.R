metadata_train_test <-
  function(metadata, train_ids, test_ids) {
    stopifnot(any(colnames(metadata) %in% "sampleID"))

    if (!is.null(train_ids) & !is.null(test_ids)) {
      metadata_train <-
        filter(metadata, sampleID %in% train_ids)
      
      metadata_test <-
        filter(metadata, sampleID %in% test_ids)
    } else if (is.null(train_ids) & !is.null(test_ids)) {
      metadata_test <-
        filter(metadata, sampleID %in% test_ids)
      
      metadata_train <-
        filter(metadata, !sampleID %in% metadata_test$sampleID)
    } else if (!is.null(train_ids) & is.null(test_ids)) {
      metadata_train <-
        filter(metadata, sampleID %in% train_ids)
      
      metadata_test <-
        filter(metadata, !sampleID %in% metadata_train$sampleID)
    }
    
    return(list(metadata_train = metadata_train, metadata_test = metadata_test))
    
  }

#' @export
cox_regression_lasso <-
  function(metadata,
           counts,
           train_ids = NULL,
           test_ids = NULL,
           col_event = "",
           col_time = "") {
    stopifnot(is.character(col_event) & is.character(col_time))
    stopifnot(all(sapply(counts, is.numeric)))
    
    if (col_event == "" | col_time == "") {
      stop("Name of event and time column must be provided at col_event and col_time")
    }

    
    metadata[[col_time]] <- as.numeric(metadata[[col_time]])

    metadata_split <-
      metadata_train_test(metadata = metadata,
                          train_ids = train_ids,
                          test_ids = test_ids)
    
    metadata_train <- metadata_split$metadata_train
    metadata_test <- metadata_split$metadata_test
    

    print("Cox_regressiom")
    
    
    metadata_train <- dplyr::select(metadata_train, c(
      sampleID,
      dplyr::all_of(col_event),
      dplyr::all_of(col_time)
    ))
    metadata_test <- dplyr::select(metadata_test, c(
      sampleID,
      dplyr::all_of(col_event),
      dplyr::all_of(col_time)
    ))
    
    n_latent <- ncol(counts)
    
    counts <- tibble::rownames_to_column(counts, "sampleID")
    
    train_surv <- 
      tidyr::drop_na(
      tibble::column_to_rownames(
        left_join(metadata_train, counts, by = "sampleID"),
        "sampleID"
      ),
      c(dplyr::all_of(col_event), dplyr::all_of(col_time))
      )
    
    train_surv <- train_surv[train_surv[[col_time]] > 0, ]
    
    print(
      paste0(
        "N. ",
        sum(!metadata_train$sampleID %in% rownames(train_surv)),
        " train patients dropped due to missing event and/or time information"
      )
    )
    train_surv$surv_obj <- survival::Surv(time = train_surv[[col_time]], event = train_surv[[col_event]])
    
    test_surv <- 
      tidyr::drop_na(
      tibble::column_to_rownames(left_join(metadata_test, counts, by = "sampleID"), "sampleID"),
      c(dplyr::all_of(col_event), dplyr::all_of(col_time))
    )
    
    test_surv <- test_surv[test_surv[[col_time]] > 0, ]
    
    
    print(
      paste0(
        "N. ",
        sum(!metadata_test$sampleID %in% rownames(test_surv)),
        " test patients dropped due to missing event and/or time information"
      )
    )
    test_surv$surv_obj <- survival::Surv(time = test_surv[[col_time]], event = test_surv[[col_event]])
    
    stopifnot(!any(rownames(train_surv) %in% rownames(test_surv)))
    stopifnot(!any(rownames(test_surv) %in% rownames(train_surv)))
    
    
    lr_rec <-
      recipes::update_role(
        recipes::recipe(surv_obj ~ . , data = train_surv),
        dplyr::all_of(col_event),
        dplyr::all_of(col_time),
        new_role = "Result"
      )
    
    requireNamespace("censored", quietly = TRUE)
    
    lr_mod <-
      parsnip::set_engine(
        parsnip::proportional_hazards(mixture = tune::tune(), penalty = tune::tune()),
        "glmnet",
        cox.ties = "breslow"
      )
    
    lr_wf <-
      workflows::add_recipe(workflows::add_model(workflows::workflow() , lr_mod), lr_rec)
    
    set.seed(123)
    
    folds <- rsample::vfold_cv(train_surv, v = 10, strata = all_of(col_event))
    
    grid <- dials::grid_regular(dials::penalty(range = c(-4, 1)),
                                dials::mixture(range = c(0, 1)),
                                levels = 10)
    
    res_ml <- tune::tune_grid(
      lr_wf,
      resamples = folds,
      grid = grid,
      metrics = yardstick::metric_set(yardstick::concordance_survival),
      control = tune::control_grid(save_pred = TRUE)
    )
    
    best_params <- tune::select_best(res_ml, metric = "concordance_survival")
    
    final_wf <- tune::finalize_workflow(lr_wf, best_params)
    
    final_fit <- parsnip::fit(final_wf, data = train_surv)
    
    coef_tbl <-
      dplyr::arrange(dplyr::filter(generics::tidy(final_fit), estimate != 0),
                     dplyr::desc(abs(estimate)))
    
    if (nrow(coef_tbl) == 0) {
      data.frame(c_index = 0,
                 ph = 0,
                 prop_pen = 0)
    } else{
      st_pred <- stats::predict(final_fit, new_data = test_surv, type = "linear_pred")
      
      c_results <- survival::concordance(surv_obj ~ st_pred$.pred_linear_pred,
                                         data = test_surv,
                                         reverse = TRUE)
      
      
      prepped_recipe <- workflows::extract_recipe(final_fit)
      processed_train <- recipes::bake(prepped_recipe, new_data = train_surv)
      
      active_genes <-
        dplyr::pull(dplyr::filter(coef_tbl, term != "penalty"), term)
      
      
      diag_formula <- as.formula(paste("surv_obj ~", paste(active_genes, collapse = " + ")))
      
      diag_model <- survival::coxph(diag_formula, data = processed_train)
      
      ph_test <- survival::cox.zph(diag_model)
      
      print("Cox regression done")
      
      data.frame(
        c_index = c_results$concordance,
        ph = min(ph_test$table[, colnames(ph_test$table) == "p"]),
        prop_pen = length(active_genes) / n_latent
      )
      
    }
  }


pc_obj <-
  function(metadata,
           counts,
           train_ids = "",
           test_ids = "") {
    stopifnot(all(sapply(counts, is.numeric)))
    
    
    metadata_split <- 
      metadata_train_test(metadata = metadata,
                        train_ids = train_ids,
                        test_ids = test_ids)
    
    metadata_train <- metadata_split$metadata_train
    metadata_test <- metadata_split$metadata_test
    

    counts <- tibble::rownames_to_column(counts, "sampleID")
    
    train_surv <-
      tibble::column_to_rownames(dplyr::left_join(dplyr::select(metadata_train, "sampleID"), counts, by = "sampleID"),
                                 "sampleID")
    
    test_surv <-
      tibble::column_to_rownames(dplyr::left_join(dplyr::select(metadata_test, "sampleID"), counts, by = "sampleID"),
                                 "sampleID")
    
    print("here0")
    print(train_surv[1:5,1:5])
    print(class(train_surv))
    pca_train <- stats::prcomp(train_surv)
    
    pca_test <- stats::predict(pca_train, newdata = test_surv)
    
    return(
      list(
        pca_train = pca_train,
        pca_test = pca_test,
        train_surv = train_surv,
        test_surv = test_surv
      )
    )
    
  }

pc_res <-
  function(metadata,
           counts,
           train_ids = "",
           test_ids = "") {
    print("PCA")
    
    pca_obj <- pc_obj(metadata = metadata, counts = counts, train_ids = train_ids, test_ids = test_ids)
    
    pca_train <- pca_obj$pca_train
    pca_test <- pca_obj$pca_test
    train_surv <- pca_obj$train_surv
    test_surv <- pca_obj$test_surv
    
    sig_pca_train <- sigPCA::sigPCA(train_surv)
    
    total_var_train <- sum(apply(train_surv, 2, var))
    total_var_test <- sum(apply(test_surv, 2, var))
    
    var_explained <-
      (pca_train$sdev^2) / total_var_train
    
    cum_percent <- cumsum(var_explained) * 100

    var_explained_test <-
      apply(pca_test, 2, var) / total_var_test

    cum_percent_test <- cumsum(var_explained_test) * 100

    pc50_tr <- which(cum_percent >= 50)[1]
    pc50_test <- which(cum_percent_test >= 50)[1]

  if (is.na(pc50_tr))
      pc50_tr <- NA_integer_
    if (is.na(pc50_test))
      pc50_test <- NA_integer_
    
    print("PCAdone")
    
    data.frame(
      n_sig_pc_tr = length(sig_pca_train$significant_components),
      
      cumVar_PC1_train = cum_percent[1],
      cumVar_PC1PC2_train = cum_percent[2],
      
      cumVar_PC1_test = var_explained_test[1] * 100,
      cumVar_PC1PC2_test = sum(var_explained_test[1:2]) * 100,
      
      pc50_tr = pc50_tr,
      pc50_test = pc50_test
    )
    
  }


svm <- function(metadata,
                counts,
                class = "",
                train_ids = "",
                test_ids = "",
                rna_train_ids = "",
                rna_test_ids = "",
                pcnt = "") {
  stopifnot(is.character(class), length(class) == 1, nzchar(class))
  stopifnot(all(sapply(counts, is.numeric)))
  
  metadata_split <-
    metadata_train_test(metadata = metadata,
                        train_ids = train_ids,
                        test_ids = test_ids)
  
  metadata_train <- metadata_split$metadata_train
  metadata_test <- metadata_split$metadata_test
  
  print("SVM")
  
  colname <- paste0('correct_', class)
  overall <- paste0("SVM_", class)
  
  if ((pcnt == 0 | pcnt == 100) & class == "rnaseq") {
    x <-
      data_frame("{colname}" := NA,
                 youden_j = NA)
    
    return(x)
    
  } else{
    grid_idx <- (pcnt / 10) + 1
    train_id <- rna_train_ids
    test_id <- rna_test_ids
    metadata_train <-
      dplyr::mutate(metadata_train, rnaseq = ifelse(sampleID %in% c(train_id, test_id), "YES", "NO"))
    metadata_test <-
      dplyr::mutate(metadata_test, rnaseq = ifelse(sampleID %in% c(train_id, test_id), "YES", "NO"))
    
    
    counts <- tibble::rownames_to_column(counts, "sampleID")
    
    train <-
      dplyr::mutate(
        tidyr::drop_na(
          tibble::column_to_rownames(
            dplyr::left_join(dplyr::select(
              metadata_train, c(dplyr::all_of(class), sampleID)
            ), counts, by = "sampleID"),
            "sampleID"
          ),
          dplyr::all_of(class)
        ),
        dplyr::across(dplyr::all_of(class), as.factor)
      )
    
    
    test <-
      dplyr::mutate(
        tidyr::drop_na(
          tibble::column_to_rownames(
            dplyr::left_join(dplyr::select(
              metadata_test, c(dplyr::all_of(class), sampleID)
            ), counts, by = "sampleID"),
            "sampleID"
          ),
          dplyr::all_of(class)
        ),
        dplyr::across(dplyr::all_of(class), as.factor)
      )
    
    
    folds <- rsample::vfold_cv(train, v = 3, strata = dplyr::all_of(class))
    
    fml <- reformulate(".", response = class)
    
    recipe <-
      themis::step_downsample(recipes::recipe(fml, data = train), dplyr::all_of(class))
    
    svm_mod <-
      parsnip::set_engine(
        parsnip::svm_rbf(
          mode = "classification",
          cost = tune::tune(),
          rbf_sigma = tune::tune()
        ),
        "kernlab"
      )
    
    svm_wflow <-
      workflows::add_recipe(workflows::add_model(workflows::workflow(), svm_mod),
                            recipe)
    
    svm_set <- parsnip::extract_parameter_set_dials(svm_wflow)
    
    search_res <-
      tune::tune_bayes(
        svm_wflow,
        resamples = folds,
        param_info = svm_set,
        initial = 5,
        iter = 10,
        metrics = yardstick::metric_set(yardstick::roc_auc),
        control = tune::control_bayes(no_improve = 5, verbose = TRUE)
      )
    
    best_params <- tune::select_best(search_res, metric = "roc_auc")
    final_wf <- tune::finalize_workflow(svm_wflow, best_params)
    final_fit <- parsnip::fit(final_wf, data = train)
    
    x <-
      mutate(
        parsnip::augment(final_fit, test),
        corr = .pred_class == .data[[class]],
        .pred_class = as.numeric(.pred_class)
      )
    
    sensit <-
      yardstick::sens(
        parsnip::augment(final_fit, test),
        truth = dplyr::all_of(class),
        estimate = .pred_class
      )
    
    specif <-
      yardstick::spec(
        parsnip::augment(final_fit, test),
        truth = dplyr::all_of(class),
        estimate = .pred_class
      )
    
    youden_j <- (sensit$.estimate + specif$.estimate) - 1
    
    print("SVM done")
    
    dplyr::rename(
      dplyr::mutate(
        dplyr::summarise(x, correct = mean(corr)),
        youden_j = youden_j
      ),
      "{colname}" := correct
    )
  }
}





random_forest <-
  function(metadata,
           counts,
           train_ids = NULL,
           test_ids = NULL,
           col_event = "") {
    stopifnot(is.character(col_event) & is.character(col_time))
    stopifnot(all(sapply(counts, is.numeric)))
    
    if (col_event == "" | col_time == "") {
      stop("Name of event and time column must be provided at col_event and col_time")
    }
    
    print("rand_forrest")
    
    metadata[[col_event]] <- factor(metadata[[col_event]])
    
    metadata_split <-
      metadata_train_test(metadata = metadata,
                          train_ids = train_ids,
                          test_ids = test_ids)
    
    metadata_train <- metadata_split$metadata_train
    metadata_test <- metadata_split$metadata_test
    
    print("rand_forrest")
    
    metadata_train <- dplyr::select(metadata_train, c(sampleID, dplyr::all_of(col_event)))
    metadata_test <- dplyr::select(metadata_test, c(sampleID, dplyr::all_of(col_event)))
    
    n_latent <- ncol(counts)
    
    counts <- tibble::rownames_to_column(counts, "sampleID")
    
    
    train_surv <- tidyr::drop_na(tibble::column_to_rownames(
      left_join(metadata_train, counts, by = "sampleID"),
      "sampleID"
    ),
    c(dplyr::all_of(col_event)))
    print(paste0(
      "N. ",
      sum(!metadata_train$sampleID %in% rownames(train_surv)),
      " train patients dropped due to missing event information"
    ))
    
    test_surv <- tidyr::drop_na(tibble::column_to_rownames(left_join(metadata_test, counts, by = "sampleID"), "sampleID"),
                                c(dplyr::all_of(col_event)))
    print(paste0(
      "N. ",
      sum(!metadata_test$sampleID %in% rownames(test_surv)),
      " test patients dropped due to missing event information"
    ))
    
    
    stopifnot(!any(rownames(train_surv) %in% rownames(test_surv)))
    stopifnot(!any(rownames(test_surv) %in% rownames(train_surv)))
    
    form_pre <- paste0(dplyr::all_of(col_event), "~ .")
    
    form <- stats::as.formula(form_pre)

    rf_rec <-
      recipes::recipe(form , data = train_surv)
    
    rf_mod <-
      parsnip::set_mode(parsnip::set_engine(parsnip::rand_forest(trees = 1000), "ranger"),
                        "classification")
    
    
    rf_wf <-
      workflows::add_recipe(workflows::add_model(workflows::workflow(), rf_mod), rf_rec)
    
    
    final_fit <- parsnip::fit(rf_wf, data = train_surv)
    
    test_pred <-
      dplyr::bind_cols(
        dplyr::bind_cols(
          stats::predict(final_fit, test_surv),
          stats::predict(final_fit, test_surv, type = "prob")
        ),
        dplyr::select(test_surv, SURVIVAL)
      )
    
    res <-
      dplyr::rename(
        dplyr::select(
          dplyr::bind_rows(
            yardstick::roc_auc(
              dplyr::mutate(test_pred, .pred_class = as.numeric(.pred_class)),
              truth = dplyr::all_of(col_event),
              .pred_class
            ),
            yardstick::accuracy(test_pred, truth = dplyr::all_of(col_event), .pred_class)
          ),
          .metric,
          .estimate
        ),
        "test" = ".metric",
        "value" =  ".estimate"
      )
    
    print("rand_forrestdone")
    
    return(res)
    
  }


downstream_all <-
  function(metadata,
           counts,
           train_ids = "",
           test_ids = "",
           rna_train_ids = "",
           rna_test_ids = "",
           pcnt = "",
           class = "",
           col_event = "",
           col_time = "") {
    cox <-
      cox_regression_lasso(
        metadata = metadata,
        counts = counts,
        train_ids = train_ids,
        test_ids = test_ids,
        col_event = col_event,
        col_time = col_time
      )
    
    cox_long <-
      dplyr::mutate(tidyr::pivot_longer(
        cox,
        cols = c(c_index, ph, prop_pen),
        names_to = "test",
        values_to = "value"
      ),
      overall = "Cox")
    
    pca <-
      pc_res(
        metadata = metadata,
        counts = counts,
        train_ids = train_ids,
        test_ids = test_ids
      )
    
    pca_long <-
      dplyr::mutate(
        tidyr::pivot_longer(
          pca,
          cols = everything(),
          names_to = "test",
          values_to = "value"
        ),
        overall = "PCA"
      )

    svm <-
      svm(
        metadata = metadata,
        counts = counts,
        class = class,
        train_ids = train_ids,
        test_ids = test_ids,
        rna_train_ids = rna_train_ids,
        rna_test_ids = rna_test_ids,
        pcnt = pcnt
      )
    

        
    smv_long <-
      dplyr::mutate(tidyr::pivot_longer(
        svm,
        cols = everything(),
        names_to = "test",
        values_to = "value"
      ),
      overall = "SVM")
    

    sv_plat <-
      svm(
        metadata = metadata,
        counts = counts,
        class = "rnaseq",
        train_ids = train_ids,
        test_ids = test_ids,
        rna_train_ids = rna_train_ids,
        rna_test_ids = rna_test_ids,
        pcnt = pcnt
      )
    
    sv_plat_long <-
      dplyr::mutate(tidyr::pivot_longer(
        sv_plat,
        cols = everything(),
        names_to = "test",
        values_to = "value"
      ),
      overall = "SVM_plat")
    
    rf <-
      random_forest(
        metadata = metadata,
        counts = counts,
        train_ids = train_ids,
        test_ids = test_ids,
        col_event = col_event
      )
    
    rf_long <-
      dplyr::mutate(
        rf,
      overall = "RF")
    
    bound <-
      rbind(
        cox_long,
        pca_long,
        svm_long,
        sv_plat_long,
        rf_long
        
      )
    
    return(bound)
    
  }

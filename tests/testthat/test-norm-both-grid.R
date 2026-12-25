
set.seed(37)
df <- as.data.frame(matrix(rnorm(10000), nrow = 50))

rownames(df) <-  paste0(
  sample(letters, 50, replace = TRUE),
  sample(letters, 50, replace = TRUE),
  sample(letters, 50, replace = TRUE)
)

x_micro <- pmax(rnorm(10000, mean = 50, sd = 10), 0)
df_micro <- as.data.frame(matrix(log1p(x_micro), nrow = 50))

rownames(df_micro) <- rownames(df)

df_train <- df[, sample(colnames(df), 160)]

df_train_micro <- df_micro[, colnames(df_micro) %in% colnames(df_train)]

df_test <- df[, !colnames(df) %in% colnames(df_train)]

df_test_micro <- df_micro[, colnames(df_micro) %in% colnames(df_test)]

stopifnot(!any(colnames(df_test) %in% colnames(df_train)))
stopifnot(!any(colnames(df_test_micro) %in% colnames(df_train_micro)))
stopifnot(all(colnames(df_test_micro) %in% colnames(df_test)))
stopifnot(all(colnames(df_train_micro) %in% colnames(df_train)))

train_grid <- train_grid_rec(train_ids = colnames(df_train), n_grids = 3)

test_grid <- test_grid_rec(test_ids = colnames(df_test), n_grids = 3)

res <-
  norm_both_grid(
    train_grid = train_grid,
    test_grid = test_grid,
    rna_train_norm = df_train,
    microarray_train = df_train_micro,
    rna_train_raw = df_train,
    rna_test_norm = df_test,
    rna_test_raw = df_test,
    microarray_test = df_test_micro,
    save = "list"
  )


# z score

z <- z_score(df)

z_micro <- z_score(df_micro)

all.equal(mean(as.matrix(df)), 0)
all.equal(mean(as.matrix(df_micro)), 0)

all.equal(sd(as.matrix(df)), 1)
all.equal(sd(as.matrix(df_micro)), 1)

all.equal(mean(z), 0)
all.equal(mean(z_micro), 0)

all.equal(sd(z), 1)
all.equal(sd(z_micro), 1)


# qn, npn, tdm, z, no
# qn sing, npn, nada, z, no

# 0 qn

qn_0 <- preprocessCore::normalize.quantiles(x = as.matrix(df_train_micro), keep.names = TRUE)

qn_0_test <- preprocessCore::normalize.quantiles(x = as.matrix(df_test_micro), keep.names = TRUE)

qn_0_res <- res[[1]]$train$qn_single_0_train

qn_0_res_test <- res[[1]]$test$qn_single_0_test


stopifnot(all(colnames(qn_0_res) == colnames(qn_0)))
stopifnot(all(rownames(qn_0_res) == rownames(qn_0)))
stopifnot(all(colnames(qn_0_res_test) == colnames(qn_0_test)))
stopifnot(all(rownames(qn_0_res_test) == rownames(qn_0_test)))


testthat::expect_equal(qn_0_res, qn_0, tolerance = 0)

testthat::expect_equal(qn_0_res_test, qn_0_test, tolerance = 0)


# 0 npn

npn_0 <- t(huge::huge.npn(t(df_train_micro), npn.func = "shrinkage"))

npn_0_test <- t(huge::huge.npn(t(df_test_micro), npn.func = "shrinkage"))

npn_0_res <- res[[1]]$train$npn_single_0_train

npn_0_res_test <- res[[1]]$test$npn_single_0_test


stopifnot(all(colnames(npn_0_res) == colnames(npn_0)))
stopifnot(all(rownames(npn_0_res) == rownames(npn_0)))
stopifnot(all(colnames(npn_0_res_test) == colnames(npn_0_test)))
stopifnot(all(rownames(npn_0_res_test) == rownames(npn_0_test)))

testthat::expect_equal(npn_0_res, npn_0, tolerance = 0)

testthat::expect_equal(npn_0_res_test, npn_0_test, tolerance = 0)

# 0 tdm / no

leave_0 <- df_train_micro

leave_0_test <- df_test_micro

leave_0_res <- res[[1]]$train$tdm_single_0_train

leave_0_res_test <- res[[1]]$test$tdm_single_0_test


stopifnot(all(colnames(leave_0_res) == colnames(leave_0)))
stopifnot(all(rownames(leave_0_res) == rownames(leave_0)))
stopifnot(all(colnames(leave_0_res_test) == colnames(leave_0_test)))
stopifnot(all(rownames(leave_0_res_test) == rownames(leave_0_test)))

testthat::expect_equal(leave_0_res, leave_0, tolerance = 0)

testthat::expect_equal(leave_0_res_test, leave_0_test, tolerance = 0)

# 0 z

z_0 <- z_score(df_train_micro)

z_0_test <- z_score(df_test_micro)

z_0_res <- res[[1]]$train$z_single_0_train

z_0_res_test <- res[[1]]$test$z_single_0_test


stopifnot(all(colnames(z_0_res) == colnames(z_0)))
stopifnot(all(rownames(z_0_res) == rownames(z_0)))
stopifnot(all(colnames(z_0_res_test) == colnames(z_0_test)))
stopifnot(all(rownames(z_0_res_test) == rownames(z_0_test)))

testthat::expect_equal(z_0_res, z_0, tolerance = 0)

testthat::expect_equal(z_0_res_test, z_0_test, tolerance = 0)


# 50 qn

df_50 <- df_train[, colnames(df_train) %in% train_grid[[2]]]
df_50_m <- df_train_micro[, !colnames(df_train_micro) %in%  colnames(df_50)]
df_50_test <- df_test[, colnames(df_test) %in% test_grid[[2]]]
df_50_m_test <- df_test_micro[, !colnames(df_test_micro) %in% colnames(df_50_test)]

target_vec <- preprocessCore::normalize.quantiles.determine.target(x = as.matrix(df_50_m))

qn_50 <- preprocessCore::normalize.quantiles.use.target(x = as.matrix(df_50),
                                                        target = target_vec,
                                                        copy = TRUE)
dimnames(qn_50) <- dimnames(df_50)
qn_50_res <- res[[2]]$train$qn_double_0.5_train
qn_50_fin <- cbind(qn_50, df_50_m)


qn_50_test <- preprocessCore::normalize.quantiles.use.target(x = as.matrix(df_50_test),
                                                             target = target_vec,
                                                             copy = TRUE)
dimnames(qn_50_test) <- dimnames(df_50_test)
qn_50_res_test <- res[[2]]$test$qn_double_0.5_test
qn_50_fin_test <- cbind(qn_50_test, df_50_m_test)

if (all(colnames(qn_50_res_test) %in% colnames(qn_50_fin_test))) {
  qn_50_res_test <- qn_50_res_test[, match(colnames(qn_50_fin_test), colnames(qn_50_res_test))]
}

stopifnot(all(colnames(qn_50_res) == colnames(qn_50_fin)))
stopifnot(all(rownames(qn_50_res) == rownames(qn_50_fin)))
stopifnot(all(colnames(qn_50_res_test) == colnames(qn_50_fin_test)))
stopifnot(all(rownames(qn_50_res_test) == rownames(qn_50_fin_test)))

testthat::expect_equal(qn_50_res, qn_50_fin, tolerance = 0)

testthat::expect_equal(qn_50_res_test, qn_50_fin_test, tolerance = 0)


# 50 npn

npn_50 <- t(huge::huge.npn(t(df_50), npn.func = "shrinkage"))
npn_50_m <- t(huge::huge.npn(t(df_50_m), npn.func = "shrinkage"))
npn_50_res <- res[[2]]$train$npn_double_0.5_train
npn_50_fin <- as.data.frame(cbind(npn_50, npn_50_m))

npn_50_test <- t(huge::huge.npn(t(df_50_test), npn.func = "shrinkage"))
npn_50_m_test <- t(huge::huge.npn(t(df_50_m_test), npn.func = "shrinkage"))
npn_50_res_test <- res[[2]]$test$npn_double_0.5_test
npn_50_fin_test <- as.data.frame(cbind(npn_50_test, npn_50_m_test))

if ((all(colnames(npn_50_res) %in% colnames(npn_50_fin)) &
     all(colnames(npn_50_res_test) %in% colnames(npn_50_fin_test)))) {
  npn_50_res <- npn_50_res[, match(colnames(npn_50_fin), colnames(npn_50_res))]
  npn_50_res_test <- npn_50_res_test[, match(colnames(npn_50_fin_test), colnames(npn_50_res_test))]
} else
  ("Not")


stopifnot(all(colnames(npn_50_res) == colnames(npn_50_fin)))
stopifnot(all(rownames(npn_50_res) == rownames(npn_50_fin)))
stopifnot(all(colnames(npn_50_res_test) == colnames(npn_50_fin_test)))
stopifnot(all(rownames(npn_50_res_test) == rownames(npn_50_fin_test)))

testthat::expect_equal(npn_50_res, npn_50_fin, tolerance = 0)

testthat::expect_equal(npn_50_res_test, npn_50_fin_test, tolerance = 0)

# 50 tdm

tdm_50 <- tibble::column_to_rownames(TDM::tdm_transform(
  target_data = data.table::as.data.table(tibble::rownames_to_column(df_50, "gene")),
  ref_data = data.table::as.data.table(tibble::rownames_to_column(df_50_m, "gene")),
  negative = FALSE,
  filter_p = FALSE,
  inv_reference = TRUE,
  log_target = TRUE
), "gene")
tdm_50_fin <- cbind(tdm_50, df_50_m)
tdm_50_res <- res[[2]]$train$tdm_double_0.5_train


tdm_50_test <-  tibble::column_to_rownames(TDM::tdm_transform(
  target_data = data.table::as.data.table(tibble::rownames_to_column(df_50_test, "gene")),
  ref_data = data.table::as.data.table(tibble::rownames_to_column(df_50_m, "gene")),
  negative = FALSE,
  filter_p = FALSE,
  inv_reference = TRUE,
  log_target = TRUE
), "gene")
tdm_50_res_test <- res[[2]]$test$tdm_double_0.5_test
tdm_50_fin_test <- cbind(tdm_50_test, df_50_m_test)


if ((all(colnames(tdm_50_res) %in% colnames(tdm_50_fin)) &
     all(colnames(tdm_50_res_test) %in% colnames(tdm_50_fin_test)))) {
  tdm_50_res <- tdm_50_res[, match(colnames(tdm_50_fin), colnames(tdm_50_res))]
  tdm_50_res_test <- tdm_50_res_test[, match(colnames(tdm_50_fin_test), colnames(tdm_50_res_test))]
} else{
  ("Not")
}

stopifnot(all(colnames(tdm_50_res) == colnames(tdm_50_fin)))
stopifnot(all(rownames(tdm_50_res) == rownames(tdm_50_fin)))
stopifnot(all(colnames(tdm_50_res_test) == colnames(tdm_50_fin_test)))
stopifnot(all(rownames(tdm_50_res_test) == rownames(tdm_50_fin_test)))

testthat::expect_equal(tdm_50_res, tdm_50_fin, tolerance = 0)

testthat::expect_equal(tdm_50_res_test, tdm_50_fin_test, tolerance = 0)

# 50 z

z_50 <- z_score(df_50)
z_50_m <- z_score(df_50_m)
z_50_fin <- as.data.frame(cbind(z_50, z_50_m))
z_50_res <- res[[2]]$train$z_double_0.5_train


z_50_test <-  z_score(df_50_test)
z_50_test_m <- z_score(df_50_m_test)
z_50_res_test <- res[[2]]$test$z_double_0.5_test
z_50_fin_test <- as.data.frame(cbind(z_50_test, z_50_test_m))


if ((all(colnames(z_50_res) %in% colnames(z_50_fin)) &
     all(colnames(z_50_res_test) %in% colnames(z_50_fin_test)))) {
  z_50_res <- z_50_res[, match(colnames(z_50_fin), colnames(z_50_res))]
  z_50_res_test <- z_50_res_test[, match(colnames(z_50_fin_test), colnames(z_50_res_test))]
} else{
  ("Not")
}

stopifnot(all(colnames(z_50_res) == colnames(z_50_fin)))
stopifnot(all(rownames(z_50_res) == rownames(z_50_fin)))
stopifnot(all(colnames(z_50_res_test) == colnames(z_50_fin_test)))
stopifnot(all(rownames(z_50_res_test) == rownames(z_50_fin_test)))

testthat::expect_equal(z_50_res, z_50_fin, tolerance = 0)

testthat::expect_equal(z_50_res_test, z_50_fin_test, tolerance = 0)

# 50 leave

leave_50 <- df_50
leave_50_m <- df_50_m
leave_50_fin <- cbind(leave_50, leave_50_m)
leave_50_res <- res[[2]]$train$no_double_0.5_train


leave_50_test <-  df_50_test
leave_50_test_m <- df_50_m_test
leave_50_res_test <- res[[2]]$test$no_double_0.5_test
leave_50_fin_test <- cbind(leave_50_test, leave_50_test_m)


if ((all(colnames(leave_50_res) %in% colnames(leave_50_fin)) &
     all(colnames(leave_50_res_test) %in% colnames(leave_50_fin_test)))) {
  leave_50_res <- leave_50_res[, match(colnames(leave_50_fin), colnames(leave_50_res))]
  leave_50_res_test <- leave_50_res_test[, match(colnames(leave_50_fin_test), colnames(leave_50_res_test))]
} else{
  ("Not")
}

stopifnot(all(colnames(leave_50_res) == colnames(leave_50_fin)))
stopifnot(all(rownames(leave_50_res) == rownames(leave_50_fin)))
stopifnot(all(colnames(leave_50_res_test) == colnames(leave_50_fin_test)))
stopifnot(all(rownames(leave_50_res_test) == rownames(leave_50_fin_test)))

testthat::expect_equal(leave_50_res, leave_50_fin, tolerance = 0)

testthat::expect_equal(leave_50_res_test, leave_50_fin_test, tolerance = 0)


# 100 qn

qn_100 <- preprocessCore::normalize.quantiles(x = as.matrix(df_train), keep.names = TRUE)

qn_100_test <- preprocessCore::normalize.quantiles(x = as.matrix(df_test), keep.names = TRUE)

qn_100_res <- res[[3]]$train$qn_single_1_train

qn_100_res_test <- res[[3]]$test$qn_single_1_test

if ((all(colnames(qn_100_res) %in% colnames(qn_100)) &
     all(colnames(qn_100_res_test) %in% colnames(qn_100_test)))) {
  qn_100_res <- qn_100_res[, match(colnames(qn_100_res), colnames(qn_100_res))]
  qn_100_test <- qn_100_test[, match(colnames(qn_100_res_test), colnames(qn_100_test))]
} else{
  ("Not")
}


stopifnot(all(colnames(qn_100_res) == colnames(qn_100)))
stopifnot(all(rownames(qn_100_res) == rownames(qn_100)))
stopifnot(all(colnames(qn_100_res_test) == colnames(qn_100_test)))
stopifnot(all(rownames(qn_100_res_test) == rownames(qn_100_test)))


testthat::expect_equal(qn_100_res, qn_100, tolerance = 0)

testthat::expect_equal(qn_100_res_test, qn_100_test, tolerance = 0)


# 100 npn

npn_100 <- t(huge::huge.npn(t(df_train), npn.func = "shrinkage"))

npn_100_test <- t(huge::huge.npn(t(df_test), npn.func = "shrinkage"))

npn_100_res <- res[[3]]$train$npn_single_1_train

npn_100_res_test <- res[[3]]$test$npn_single_1_test


stopifnot(all(colnames(npn_100_res) == colnames(npn_100)))
stopifnot(all(rownames(npn_100_res) == rownames(npn_100)))
stopifnot(all(colnames(npn_100_res_test) == colnames(npn_100_test)))
stopifnot(all(rownames(npn_100_res_test) == rownames(npn_100_test)))

testthat::expect_equal(npn_100_res, npn_100, tolerance = 0)

testthat::expect_equal(npn_100_res_test, npn_100_test, tolerance = 0)

# 100 tdm / no

leave_100 <- df_train

leave_100_test <- df_test

leave_100_res <- res[[3]]$train$tdm_single_1_train

leave_100_res_test <- res[[3]]$test$tdm_single_1_test


stopifnot(all(colnames(leave_100_res) == colnames(leave_100)))
stopifnot(all(rownames(leave_100_res) == rownames(leave_100)))
stopifnot(all(colnames(leave_100_res_test) == colnames(leave_100_test)))
stopifnot(all(rownames(leave_100_res_test) == rownames(leave_100_test)))

testthat::expect_equal(leave_100_res, leave_100, tolerance = 0)

testthat::expect_equal(leave_100_res_test, leave_100_test, tolerance = 0)

# 100 z

z_100 <- z_score(df_train)

z_100_test <- z_score(df_test)

z_100_res <- res[[3]]$train$z_single_1_train

z_100_res_test <- res[[3]]$test$z_single_1_test


stopifnot(all(colnames(z_100_res) == colnames(z_100)))
stopifnot(all(rownames(z_100_res) == rownames(z_100)))
stopifnot(all(colnames(z_100_res_test) == colnames(z_100_test)))
stopifnot(all(rownames(z_100_res_test) == rownames(z_100_test)))

testthat::expect_equal(z_100_res, z_100, tolerance = 0)

testthat::expect_equal(z_100_res_test, z_100_test, tolerance = 0)


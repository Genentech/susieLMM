script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
source(file.path(script_dir, "common.R"))
if (file.exists(file.path(assets, "prepared.rds"))) stop("Preparation already exists; inspect before replacing it.")
old_assets <- file.path(crossfit_root, "assets")
meta <- readRDS(file.path(old_assets, "ntc_fold_manifest.rds"))
meta <- meta[order(meta$cell_index), ]
X <- readRDS(file.path(old_assets, "selected_X.rds"))
stopifnot(identical(dim(X), c(7559L, 4098L)), nrow(meta) == 2110L, !anyDuplicated(meta$cell_name))
Y <- matrix(NA_real_, nrow(X), nrow(meta), dimnames=list(rownames(X), meta$cell_name))
for (fold in 1:5) {
  z <- readRDS(file.path(old_assets, sprintf("raw_Y_fold_%02d.rds", fold)))
  at <- match(z$cell_name, meta$cell_name)
  stopifnot(!anyNA(at), identical(z$cell_index, meta$cell_index[at]), all(meta$fold[at] == fold),
            identical(rownames(z$Y_raw), rownames(X)))
  Y[, at] <- z$Y_raw
}
stopifnot(all(is.finite(Y)))
message("Estimating correlation from all ", ncol(Y), " NTCs using the exact CV input profiles")
Sigma <- corpcor::cor.shrink(t(Y), verbose=FALSE)
message("Eigendecomposing the all-NTC correlation")
e <- eigen(Sigma, symmetric=TRUE)
stopifnot(min(e$values) >= -1e-5, max(abs(diag(Sigma)-1)) < 1e-8)
Xc <- scale(X, center=TRUE, scale=FALSE)
Yc <- sweep(Y, 2, colMeans(Y), "-")
model <- list(X_tilde=crossprod(e$vectors, Xc), lambda=pmax(e$values, 0))
Y_tilde <- crossprod(e$vectors, Yc)
saveRDS(X, file.path(assets, "X.rds"), compress=FALSE)
saveRDS(Sigma, file.path(assets, "Sigma.rds"), compress=FALSE)
saveRDS(e$vectors, file.path(assets, "U.rds"), compress=FALSE)
saveRDS(model, file.path(assets, "model.rds"), compress=FALSE)
saveRDS(meta, file.path(assets, "meta.rds"))
for (task in 1:211) {
  at <- ((task-1L)*10L+1L):(task*10L)
  saveRDS(list(task=task, meta=meta[at, ], Y_raw=Y[, at, drop=FALSE],
               Y_tilde=Y_tilde[, at, drop=FALSE], y_variance=colSums(Yc[, at, drop=FALSE]^2)/(nrow(Y)-1)),
          file.path(assets, sprintf("chunk_%04d.rds", task)), compress=FALSE)
}
original_fit <- readRDS(file.path(crossfit_root, "output/result_chunk_0001.rds"))
local_functions <- new.env(parent=asNamespace("susieLMM"))
sys.source(file.path(repo, "R/susieLMM.R"), envir=local_functions)
source_matches <- identical(body(local_functions$susieLMM), body(susieLMM::susieLMM)) &&
                  identical(formals(local_functions$susieLMM), formals(susieLMM::susieLMM))
stopifnot(source_matches)
metadata <- list(n_ntc=ncol(Y), n_genes=nrow(X), n_fingerprints=ncol(X), n_chunks=211L,
                 covariance_training="all 2110 evaluated NTCs", input_source=old_assets,
                 corpcor_version=as.character(packageVersion("corpcor")),
                 susieR_version=as.character(packageVersion("susieR")),
                 susieLMM_version=as.character(packageVersion("susieLMM")),
                 original_susieR_version=original_fit$susieR_version,
                 original_susieLMM_version=original_fit$susieLMM_version,
                 installed_source_matches=source_matches, session=sessionInfo())
saveRDS(metadata, file.path(assets, "prepared.rds"))
print(metadata[setdiff(names(metadata), "session")])

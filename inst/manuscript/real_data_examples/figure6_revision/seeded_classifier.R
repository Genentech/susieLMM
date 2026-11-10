# Preserve the released classifier's calculations, but give each parallel
# query a deterministic Monte Carlo stream independent of worker scheduling.
seeded_classifier <- function() {
  fn <- RNAFingerprinting:::classify
  env <- new.env(parent=environment(fn))
  env$pbmclapply <- function(X,FUN,...) {
    seeded <- function(x) { set.seed(1448145L+as.integer(x)); FUN(x) }
    pbmcapply::pbmclapply(X,seeded,...)
  }
  environment(fn) <- env
  fn
}

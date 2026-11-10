#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args <- commandArgs(TRUE); stopifnot(length(args)==2L)
repo <- normalizePath(args[1]); out <- args[2]
root <- "/cv/scratch/u/chub9/susielmm/figure6_revision_20260911"
read_csv <- function(p) read.csv(p,check.names=FALSE,na.strings=NULL,stringsAsFactors=FALSE)
table_path <- file.path(repo,"inst/manuscript/Supplementary_Table_1_All_Drugs.csv")
baseline <- read_csv(table_path)
mapping <- read_csv(file.path(root,"covariance_comparison/summary/mappings.csv"))
key <- function(d) paste(trimws(d$Drug),d[["Dose (nM)"]],sep="\t")
stopifnot(nrow(baseline)==752L,nrow(mapping)==752L,
  !anyDuplicated(key(baseline)),!anyDuplicated(key(mapping)),setequal(key(baseline),key(mapping)))
ix <- match(key(baseline),key(mapping))
format_sets <- function(sets) {
  if (!length(sets)) return("")
  paste(sort(vapply(sets,function(g) paste0("(",paste(sort(g),collapse=" | "),")"),"")),collapse="; ")
}
parse_sets <- function(s) {
  if(!nzchar(s)) return(list())
  groups <- strsplit(s,"; ",fixed=TRUE)[[1]]
  stopifnot(all(startsWith(groups,"(")),all(endsWith(groups,")")))
  lapply(substring(groups,2L,nchar(groups)-1L),function(g) strsplit(g," | ",fixed=TRUE)[[1]])
}
canonical <- function(x) vapply(x,function(s)format_sets(parse_sets(s)),"",USE.NAMES=FALSE)
methods <- c("susieLMM Discoveries"="lmm_mean_covariance","SuSiE Discoveries"="susie_mean",
  "PC-SuSiE Discoveries"="susie_pc",
  "RNA Fingerprinting Discoveries (filtered pipeline)"="RNA Fingerprinting (official)")
updated <- baseline
for(j in 2:4) stopifnot(identical(canonical(baseline[[names(methods)[j]]]),
                                canonical(mapping[[methods[j]]][ix])))
values <- vapply(seq_len(nrow(mapping)),function(i) {
  x <- readRDS(file.path(root,"covariance_real_results",sprintf("fit_%04d.rds",i)))
  stopifnot(x$task==i,x$response==mapping$response_name[i],
            isTRUE(x$fit$converged),isTRUE(x$fit$outer_converged),length(x$fit$pip)==4098L)
  sets <- lapply(x$fit$cs,function(g) {
    if(is.numeric(g)) g <- names(x$fit$pip)[g]
    stopifnot(is.character(g),length(g)>0L,!anyNA(g),all(g %in% names(x$fit$pip)))
    g
  })
  format_sets(sets)
},"")
stopifnot(identical(values,canonical(mapping$lmm_mean_covariance)))
updated[[names(methods)[1]]] <- values[ix]
expected <- read_csv(file.path(repo,"inst/manuscript/real_data_examples/figure6_revision/covariance_figure/summary/target_retrieval.csv"))
expected <- expected[expected$dose=="all",]
names_drug <- sort(unique(trimws(mapping$Drug)))
pairs <- combn(names_drug,2)
annotations <- setNames(lapply(names_drug,function(d) {
  a <- unique(mapping$target[trimws(mapping$Drug)==d]);stopifnot(length(a)==1L)
  trimws(toupper(strsplit(a,",",fixed=TRUE)[[1]]))
}),names_drug)
truth <- apply(pairs,2,function(x) length(intersect(annotations[[x[1]]],annotations[[x[2]]]))>0L)
stopifnot(length(truth)==17578L,sum(truth)==979L)
validation <- do.call(rbind,lapply(seq_along(methods),function(j) {
  vals <- updated[[names(methods)[j]]]
  genes <- lapply(vals,function(s)unique(unlist(parse_sets(s))))
  pooled <- lapply(split(seq_len(nrow(updated)),trimws(updated$Drug)),function(i) unique(unlist(genes[i])))
  pred <- apply(pairs,2,function(x) length(intersect(pooled[[x[1]]],pooled[[x[2]]]))>0L)
  e <- expected[expected$method==methods[j],];stopifnot(nrow(e)==1L,
    sum(pred)==e$predicted_positive,sum(pred & truth)==e$true_positive)
  data.frame(method=names(methods)[j],conditions_with_discoveries=sum(nzchar(vals)),
    compounds_with_discoveries=sum(lengths(pooled)>0L),returned_groups=sum(lengths(lapply(vals,parse_sets))),
    changed_conditions_vs_previous_table=sum(canonical(vals)!=canonical(baseline[[names(methods)[j]]])),
    predicted_pairs=sum(pred),annotation_positive_pairs=sum(pred & truth),
    precision=sum(pred & truth)/sum(pred),recall=sum(pred & truth)/sum(truth))
}))
lmm_genes <- lapply(updated[[names(methods)[1]]],function(s)unique(unlist(parse_sets(s))))
stopifnot(sum(vapply(lmm_genes,function(g)"BAP1" %in% g,TRUE))==47L,
          sum(vapply(lmm_genes,function(g)"SUDS3" %in% g,TRUE))==25L)
# Archive every current table artifact before installing the verified result.
for(name in c("Supplementary_Table_1_All_Drugs.csv","Supplementary_Table_1_All_Drugs_validation.csv",
              "Supplementary_Table_1_All_Drugs_README.md")) {
  dst <- file.path(out,paste0(name,".before"))
  if(!file.exists(dst)) stopifnot(file.copy(file.path(repo,"inst/manuscript",name),dst))
}
write.csv(updated,table_path,row.names=FALSE)
write.csv(validation,file.path(repo,"inst/manuscript/Supplementary_Table_1_All_Drugs_validation.csv"),row.names=FALSE)
write.csv(validation,file.path(out,"table_validation.csv"),row.names=FALSE)
print(validation)

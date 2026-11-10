#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
suppressPackageStartupMessages(library(ggplot2))
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))))
result_root <- file.path(dirname(dirname(script_dir)), "results")
output_dir <- file.path(result_root, "figure3_pc_susie_30")
pc_files <- file.path(output_dir, sprintf("pc_seed%03d.csv",1:100))
stopifnot(all(file.exists(pc_files)))
pc <- do.call(rbind,lapply(pc_files,read.csv))
baseline_files <- unlist(lapply(c("p005","p010"),function(tag)
  list.files(file.path(result_root,"figure3_susier0166",tag),
             pattern="^unified_program_seed[0-9]+_.*_sg.*[.]csv$",full.names=TRUE)))
stopifnot(length(baseline_files)==1600L)
baseline <- do.call(rbind,lapply(baseline_files,read.csv))
common <- c("seed","nuisance_probability","effect_profile","sigma_g2","method",
            "power","fdr","total_cs","false_cs","converged","warning_count","susieR_version")
combined <- rbind(baseline[common],pc[common])
key <- c("nuisance_probability","effect_profile","sigma_g2","method")
stopifnot(nrow(baseline)==6400L,nrow(pc)==1600L,
          all(pc$baseline_reproduced),all(combined$converged),
          all(combined$susieR_version=="0.16.6"),
          !anyNA(combined[c("power","fdr")]),
          !anyDuplicated(combined[c("seed",key)]))
results <- do.call(rbind,lapply(split(combined,interaction(combined[key],drop=TRUE)),function(d) {
  stopifnot(nrow(d)==100L,setequal(d$seed,1:100))
  cbind(d[1,key,drop=FALSE],data.frame(n_replicates=nrow(d),
    mean_power=mean(d$power),sd_power=sd(d$power),
    mean_fdr=mean(d$fdr),sd_fdr=sd(d$fdr),
    mean_total_cs=mean(d$total_cs),mean_false_cs=mean(d$false_cs)))
}))
rownames(results) <- NULL
stopifnot(nrow(results)==80L)
original <- read.csv(file.path(script_dir,"original_summary.csv"))
comparison <- merge(original,results,by=key,suffixes=c("_original","_rebuilt"))
stopifnot(nrow(comparison)==64L)
for (field in c("mean_power","sd_power","mean_fdr","sd_fdr"))
  stopifnot(max(abs(comparison[[paste0(field,"_original")]] -
                    comparison[[paste0(field,"_rebuilt")]])) < 1e-12)
write.csv(combined,file.path(output_dir,"combined_replicates.csv"),row.names=FALSE)
write.csv(pc,file.path(output_dir,"pc_replicates.csv"),row.names=FALSE)
write.csv(results,file.path(output_dir,"summary.csv"),row.names=FALSE)
required_columns <- c(key,"mean_power","sd_power","mean_fdr","sd_fdr")
source(file.path(script_dir,"plot.R"))
print(results[results$sigma_g2==10,c(key,"mean_power","mean_fdr")],row.names=FALSE)
cat("All 1600 PC fits converged. All 1600 ordinary-SuSiE reproduction checks passed.\n")
print(aggregate(warning_count~method,combined,sum))
writeLines(c(capture.output(sessionInfo()),
  "PC-SuSiE: top 30 PCs of gene-centered, unscaled query controls; response-only projection.",
  "No estimated control-mean subtraction: simulation baseline mean is known to be zero.",
  "Figure shows means +/- one SD; original four methods retained from figure3_susier0166.",
  "All 1600 ordinary SuSiE refits reproduced saved credible-set metrics and residual variance.",
  "All 64 original mean/SD cells reproduced within 1e-12 of original_summary.csv.",
  "Control shrinkage intensity and covariance similarities reproduced for all conditions."),
  file.path(output_dir,"validation.txt"))

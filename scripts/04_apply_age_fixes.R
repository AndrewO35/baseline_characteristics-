# Run from the project root after 05_mean_age.R.
fixes <- source("scripts/age_fixes.R", local=new.env())$value
original <- readRDS("data/Rds/cancer_trial_characteristics_with_age.rds")
ages <- read.csv("data/mean_age.csv")
stopifnot(is.data.frame(fixes), !anyDuplicated(fixes$nct_id),
          !anyDuplicated(original$nct_id), !anyDuplicated(ages$nct_id),
          setequal(ages$nct_id, original$nct_id),
          setequal(fixes$nct_id,original$nct_id[original$sd_review]),
          setequal(fixes$nct_id,ages$nct_id[ages$sd_review]),
          all(is.finite(fixes$mean_age)), all(is.finite(fixes$sd_age)),
          all(fixes$mean_age >= 0), all(fixes$sd_age > 0))
method <- c(NCT00094497="arms_median_range", NCT00553410="median_IQR",
 NCT00617669="assumed_mean_sd_swap", NCT01077518="median_range",
 NCT01321554="geometric_proxy", NCT01327885="geometric_proxy",
 NCT01943409="combined_arms", NCT02112656="assumed_range",
 NCT02542293="global_median_range", NCT03703297="arms_median_range",
 NCT06666556="least_squares_proxy")
method[c("NCT00123487","NCT00382018","NCT00400946","NCT00617981","NCT03043872")] <- "category_PCLM"
method[c("NCT01844986","NCT01874353","NCT02296125","NCT02763579","NCT03434379","NCT04269200","NCT04305496")] <- "global_cohort"
labels <- unname(method[fixes$nct_id])
labels[is.na(labels)] <- "reported"
update_age <- function(x) {
  i <- match(fixes$nct_id,x$nct_id)
  x$age_corrected <- x$nct_id %in% fixes$nct_id
  x$mean_age[i] <- fixes$mean_age
  x$sd_age[i] <- fixes$sd_age
  x$age_method[i] <- x$sd_method[i] <- paste0("manual_",labels)
  x$sd_review[i] <- fixes$sd_age > 30
  x$age_assumption <- grepl("proxy|assumed",x$age_method)
  x$exclude_hpv <- x$nct_id=="NCT03629886"
  x
}
trials <- update_age(original)
ages <- update_age(ages)
idx <- match(ages$nct_id,trials$nct_id)
for (field in names(ages)) stopifnot(isTRUE(all.equal(ages[[field]],trials[[field]][idx])))
audit <- ages[ages$age_corrected,]
old <- match(audit$nct_id,original$nct_id)
audit$previous_mean <- original$mean_age[old]
audit$previous_sd <- original$sd_age[old]
saveRDS(trials,"data/Rds/cancer_trial_characteristics_corrected.rds")
write.csv(ages,"data/mean_age_corrected.csv",row.names=FALSE)
write.csv(audit,"data/age_corrections_audit.csv",row.names=FALSE)
print(c(updated=nrow(audit),total=nrow(trials),review=sum(ages$sd_review),
        assumptions=sum(ages$age_assumption),excluded_hpv=sum(ages$exclude_hpv)))

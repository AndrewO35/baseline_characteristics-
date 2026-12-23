library(dplyr)
trials <- readRDS("data/Rds/cancer_trial_characteristics_corrected.rds")
counts <- readRDS("data/Rds/baseline_counts.rds") %>% filter(units=="Participants",scope=="overall")
exclude <- c("NCT02066636","NCT00820755","NCT03976362","NCT00070564","NCT01328951")
restrict_sex <- function(male_prop,cancer_type) case_when(
  cancer_type=="prostate" ~ 1, cancer_type=="ovarian" ~ 0, TRUE ~ male_prop)
if(!"cancer_type" %in% names(trials)){
  types <- read.csv("data/sex_cancer_types.csv") %>% distinct(nct_id,cancer_type) %>%
    filter(!is.na(cancer_type)) %>% group_by(nct_id) %>% filter(n()==1) %>% ungroup()
  trials <- left_join(trials,types,by="nct_id")
}
raw <- bind_rows(trials$baseline_sex) %>%
  filter(title %in% c("Sex: Female, Male","Sex/Gender, Customized","Gender")) %>%
  mutate(sex=tolower(trimws(coalesce(category,classification))),
         cohort=tolower(trimws(coalesce(classification,"")))) %>%
  filter(sex %in% c("male","female"),tolower(units)=="participants") %>%
  group_by(nct_id,result_group_id) %>%
  filter(!any(grepl("global|all participants at randomization|all patients",cohort)) |
         grepl("global|all participants at randomization|all patients",cohort)) %>%
  ungroup() %>% transmute(nct_id,result_group_id,arm_title=trimws(arm),sex,param_value_num)
arms <- bind_rows(trials$baseline_sex) %>% distinct(nct_id,result_group_id,arm) %>%
  transmute(nct_id,result_group_id,arm_title=trimws(arm)) %>%
  left_join(select(counts,nct_id,result_group_id,count),by=c("nct_id","result_group_id"))
changes <- read.csv("data/arm_sex_data_change.csv") %>%
  transmute(nct_id,arm_title=trimws(arm_title),sex=tolower(category),param_value_num) %>%
  semi_join(trials,by="nct_id")
key <- c("nct_id","arm_title")
unmatched <- anti_join(changes,arms,by=key)
matched <- inner_join(changes,arms,by=key,relationship="many-to-one") %>% select(-count)
values <- anti_join(raw,matched,by=key) %>% bind_rows(matched) %>%
  group_by(nct_id,result_group_id) %>%
  summarise(male=if(sum(sex=="male")==1) param_value_num[sex=="male"] else NA_real_,
            female=if(sum(sex=="female")==1) param_value_num[sex=="female"] else NA_real_,
            .groups="drop")
arms <- left_join(arms,values,by=c("nct_id","result_group_id")) %>%
  mutate(total=tolower(arm_title)=="total",valid=male>=0 & female>=0 & male+female>0 & male+female<=count)
summ <- function(d){
 id <- d$nct_id[1]
 a <- filter(d,!total); t <- filter(d,total)
 use <- nrow(a)>0 && isTRUE(all(a$valid)) && (!nrow(t) || isTRUE(sum(a$count)==t$count[1]))
 corrected <- id %in% matched$nct_id
 source <- if(id %in% exclude) "excluded" else if(id %in% unmatched$nct_id) "check_arm_names" else if(corrected && use) "corrected_arms" else if(corrected) "check_corrections" else if(nrow(t)==1 && isTRUE(t$valid)) "total" else if(use) "summed_arms" else "check_counts"
 z <- switch(source,total=t,corrected_arms=a,summed_arms=a,NULL)
 tibble(nct_id=id,sex_method=source,male_n=if(!is.null(z)) sum(z$male) else NA_real_,
 female_n=if(!is.null(z)) sum(z$female) else NA_real_,
 sex_partial=if(!is.null(z)) sum(z$male+z$female)!=sum(z$count) else NA,
 sex_disagreement=use && nrow(t)==1 && isTRUE(t$valid) && (sum(a$male)!=t$male || sum(a$female)!=t$female))
}
results <- bind_rows(lapply(split(arms,arms$nct_id),summ))
out <- trials %>% left_join(results,by="nct_id") %>%
 mutate(sex_n=male_n+female_n,male_observed=male_n/sex_n,
 male_proportion=if_else(nct_id %in% exclude,NA_real_,restrict_sex(male_observed,tolower(cancer_type))),
 sex_override=tolower(cancer_type) %in% c("prostate","ovarian") & !nct_id %in% exclude,
 sex_review=!nct_id %in% exclude & (is.na(male_observed)|sex_partial|sex_disagreement|
 male_proportion!=male_observed|(eligible_sex=="MALE"&male_observed!=1)|(eligible_sex=="FEMALE"&male_observed!=0)))
stopifnot(identical(trials$nct_id,out$nct_id),!anyDuplicated(out$nct_id),
 all(is.na(out$male_proportion)|between(out$male_proportion,0,1)))
print(table(out$sex_method));print(colSums(!is.na(out[c("male_proportion","cancer_type")])));print(table(out$sex_review));print(unique(unmatched$nct_id))

report <- out %>% select(nct_id,official_title,cancer_type,eligible_sex,male_n,female_n,sex_n,male_observed,male_proportion,starts_with("sex_"))
saveRDS(out,"data/Rds/cancer_trial_characteristics_with_sex.rds")
write.csv(report,"data/sex_proportions.csv",row.names=FALSE)
write.csv(filter(report,sex_review),"data/sex_review.csv",row.names=FALSE)
trials <- out

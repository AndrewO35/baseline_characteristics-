# Run from aact_baseline_characteristics after the AACT extraction.
library(truncnorm)
library(ungroup)
source("scripts/04_age_data_functions.R")
trials <- readRDS("data/Rds/cancer_trial_characteristics.rds")
years <- function(value,unit) value / unname(c(y=1,m=12,w=52.1775,d=365.25)[substr(tolower(unit),1,1)])
bound <- function(x) years(as.numeric(sub(" .*","",x)),sub("^.* ","",x))
lo <- bound(trials$minimum_age)
hi <- bound(trials$maximum_age)
# Use the earlier project's age-90 convention only for open-ended age groups.
# Sample SD from counts of individual ages or bin midpoints.
count_sd <- function(x,n) {
  if(sum(n)<2 || length(x)<2) return(NA_real_)
  sqrt(sum(n*(x-weighted.mean(x,n))^2)/(sum(n)-1))
}
grouped <- function(d,a,b) {
  label <- tolower(ifelse(is.na(d$category),d$classification,d$category))
  count <- d$param_value_num
  if(anyNA(label) || anyNA(count) || any(count<0) || sum(count)!=d$number_analyzed[1]) return(NULL)
  nums <- regmatches(label,gregexpr("[0-9]+",label))
  if(any(!lengths(nums)) || any(lengths(nums)>2)) return(NULL)
  first <- as.numeric(sapply(nums,"[",1))
  last <- as.numeric(sapply(nums,"[",2))
  lowgroup <- is.na(last) & grepl("<|≤|less|under|younger",label)
  highgroup <- is.na(last) & grepl(">|≥|over|older|above|\\+",label)
  lower <- ifelse(lowgroup,floor(a),first + (highgroup & grepl("above|>\\s*[0-9]",label)))
  upper <- ifelse(lowgroup,first-grepl("<\\s*[0-9]|less than|under",label),
    ifelse(highgroup,floor(b),ifelse(is.na(last),first,last-grepl("<\\s*[0-9]",label))))
  # Standard AACT bands <=18, between 18 and 65, >=65.
  middle <- grepl("between 18 and 65",label)
  lower[middle] <- if(any(lowgroup & first==18 & count>0)) 19 else 18
  upper[middle] <- 64
  i <- which(count>0)
  i <- i[order(lower[i])]
  l <- pmax(lower[i],floor(a)); u <- pmin(upper[i],floor(b))
  y <- count[i]
  if(!length(y)||any(l>u)||anyDuplicated(l)||any(u>99)||any(l<0)) return(NULL)
  if(all(l==u)) return(c(weighted.mean(l,y),"category_exact",count_sd(l,y)))
  # Resolve shared endpoints using the next band's lower limit.
  if(length(l)>1) {
    for(k in 2:length(l)) if(u[k-1]==l[k]) {
      if(grepl("<=|≤",label[i[k-1]])) l[k] <- l[k]+1 else u[k-1] <- u[k-1]-1
    }
  }
  if(any(l>u)) return(NULL)
  if(length(l)>1 && any(head(u,-1)>=tail(l,-1))) return(NULL)
  # A single occupied interval cannot determine a curve. Use midpoints for
  # single or discontinuous bands and explicitly label that approximation.
  if(length(l)==1 || any(head(u,-1)+1!=tail(l,-1)))
    return(c(weighted.mean((l+u)/2,y),"category_midpoint",count_sd((l+u)/2,y)))
  fit <- pclm(x=l,y=y,nlast=tail(u-l+1,1))
  p <- age_dist_estimator2(fitted(fit),l[1])
  if(length(p)!=100 || any(!is.finite(p)) || any(p<0)) return(NULL)
  avg <- sum((0:99)*p)
  c(avg,"category_PCLM",sqrt(sum(p*((0:99)-avg)^2)))
}
# Integrate the centered density when the analytic variance loses precision.
model_sd <- function(a,b,mu,sigma) {
  center <- etruncnorm(a,b,mu,sigma)
  spread <- suppressWarnings(sqrt(vtruncnorm(a,b,mu,sigma)))
  if(is.finite(spread) && spread>0 && spread<=(b-a)/2) return(spread)
  tryCatch({
    variance <- integrate(function(x) (x-center)^2*dtruncnorm(x,a,b,mu,sigma),
                          a,b,subdivisions=1000)$value
    if(is.finite(variance) && variance>0 && sqrt(variance)<=(b-a)/2) sqrt(variance) else NA_real_
  },error=function(e) NA_real_)
}
estimate <- function(d) {
  j <- match(d$nct_id[1],trials$nct_id)
  a <- if(is.na(lo[j])) 0 else lo[j]
  b <- if(is.na(hi[j])) Inf else hi[j]
  result <- function(i,m,method,sd_age=NA_real_,sd_method=method) data.frame(d[i,c("nct_id","result_group_id","arm","number_analyzed")],
      mean_age=as.numeric(m),age_method=method,sd_age=as.numeric(sd_age),
      sd_method=if(is.finite(as.numeric(sd_age))) sd_method else "unavailable")
  for(type in c("MEAN","MEDIAN")) {
    ii <- which(d$param_type==type & !is.na(d$param_value_num))
    if(length(ii)>1 && length(unique(years(d$param_value_num[ii],d$units[ii])))==1 && type=="MEAN") ii <- ii[1]
    if(length(ii)>1) return(result(ii[1],NA,"review_multiple"))
    if(!length(ii)) next
    i <- ii[1]
    cv <- function(x) years(x[i],d$units[i])
    m <- cv(d$param_value_num)
    if(!is.finite(m)||m<0||m>110) next
    low <- cv(d$dispersion_lower_limit)
    high <- cv(d$dispersion_upper_limit)
    kind <- d$dispersion_type[i]
    reported_sd <- cv(d$dispersion_value_num)
    if(!isTRUE(kind=="STANDARD_DEVIATION" && is.finite(reported_sd) && reported_sd>=0))
      reported_sd <- NA_real_
    if(type=="MEAN") {
      if(is.finite(reported_sd)) return(result(i,m,"reported",reported_sd,"reported"))
      # Fit the reported arithmetic mean and range/IQR jointly.
      if(kind %in% c("FULL_RANGE","INTER_QUARTILE_RANGE") &&
         isTRUE(low<high && d$number_analyzed[i]>1)) {
        aa <- min(a,low,m); bb <- max(b,high,m)
        n <- d$number_analyzed[i]
        p <- if(kind=="FULL_RANGE") 0.625/(n+0.25) else 0.25
        loss <- function(z) {
          q <- qtruncnorm(c(p,1-p),aa,bb,z[1],exp(z[2]))
          sum((q-c(low,high))^2)+(etruncnorm(aa,bb,z[1],exp(z[2]))-m)^2
        }
        fit <- tryCatch(optim(c(m,log((high-low)/(2*qnorm(1-p)))),loss),
                        error=function(e) NULL)
        if(isTRUE(fit$convergence==0)) {
          spread <- model_sd(aa,bb,fit$par[1],exp(fit$par[2]))
          if(is.finite(spread)) return(result(i,m,"reported",spread,paste0("mean_",kind)))
        }
      }
      return(result(i,m,"reported"))
    }
    if(kind %in% c("FULL_RANGE","INTER_QUARTILE_RANGE") &&
       !isTRUE(low<=m && high>=m && low<high)) next
    if(!kind %in% c("FULL_RANGE","INTER_QUARTILE_RANGE","STANDARD_DEVIATION")) next
    aa <- min(a,low,m,na.rm=TRUE); bb <- max(b,high,m,na.rm=TRUE)
    fit <- tryCatch(fit_median(aa,bb,m,low,high,cv(d$dispersion_value_num),
      kind,d$number_analyzed[i]),error=function(e) NULL)
    # Retry a stalled optimizer with more iterations, retaining the same objective.
    if(!is.null(fit) && !fit$converged) {
      retry <- fit_median
      env <- new.env(parent=environment(retry))
      env$optim <- function(par,fn) stats::optim(par,fn,control=list(maxit=3000))
      environment(retry) <- env
      fit <- tryCatch(retry(aa,bb,m,low,high,cv(d$dispersion_value_num),
        kind,d$number_analyzed[i]),error=function(e) NULL)
    }
    if(isTRUE(fit$converged)) {
      mu <- etruncnorm(aa,bb,fit$mu,fit$sigma)
      if(is.finite(mu) && mu>=aa && mu<=bb && mu<=110)
        return(result(i,mu,paste0("median_",kind),
          if(is.finite(reported_sd)) reported_sd else model_sd(aa,bb,fit$mu,fit$sigma),
          if(is.finite(reported_sd)) "reported" else paste0("median_",kind)))
    }
  }
  for(title in unique(d$title[d$param_type %in% c("COUNT_OF_PARTICIPANTS","NUMBER")])) {
    ii <- which(d$title==title & d$param_type %in% c("COUNT_OF_PARTICIPANTS","NUMBER"))
    r <- tryCatch(grouped(d[ii,],a,min(b,90)),error=function(e) NULL)
    if(length(r)) return(result(ii[1],r[1],r[2],r[3]))
  }
  result(1,NA,"review")
}
raw <- do.call(rbind,trials$baseline_age)
counts <- subset(readRDS("data/Rds/baseline_counts.rds"), units=="Participants" & scope=="overall")
stopifnot(!anyDuplicated(counts$result_group_id))
stopifnot(all(raw$result_group_id %in% counts$result_group_id))
raw$number_analyzed <- counts$count[match(raw$result_group_id,counts$result_group_id)]
raw <- raw[grepl("^age\\b",raw$title,ignore.case=TRUE),]
groups <- do.call(rbind,lapply(split(raw,raw$result_group_id),estimate))
# Prefer the registry total. Never include it in a weighted average of arms.
summarize_trial <- function(d) {
  tot <- which(tolower(trimws(d$arm))=="total")
  if(length(tot)==1 && is.finite(d$mean_age[tot])) return(d[tot,c("mean_age","age_method","sd_age","sd_method")])
  arms <- d[!seq_len(nrow(d)) %in% tot,]
  if(nrow(arms) && all(is.finite(arms$mean_age)) && isTRUE(all(arms$number_analyzed>0)) &&
     (!length(tot) || sum(arms$number_analyzed)==d$number_analyzed[tot[1]]))
  {
    n <- arms$number_analyzed
    avg <- weighted.mean(arms$mean_age,n)
    # Combine within-arm and between-arm sums of squares.
    within <- ifelse(n==1,0,(n-1)*arms$sd_age^2)
    spread <- if(sum(n)>1) sqrt(sum(within+n*(arms$mean_age-avg)^2)/(sum(n)-1)) else NA_real_
    return(data.frame(mean_age=avg,sd_age=spread,
      sd_method=if(is.finite(spread)) paste0("arms_",paste(unique(arms$sd_method),collapse="+")) else "unavailable",
      age_method=paste0("arms_",paste(unique(arms$age_method),collapse="+"))))
  }
  data.frame(mean_age=NA_real_,age_method="review",sd_age=NA_real_,sd_method="unavailable")
}
summary_age <- do.call(rbind,lapply(split(groups,groups$nct_id),summarize_trial))
trials$mean_age <- summary_age[trials$nct_id,"mean_age"]
trials$age_method <- summary_age[trials$nct_id,"age_method"]
stopifnot(!anyDuplicated(trials$nct_id),!anyNA(trials$age_method))
trials$sd_age <- summary_age[trials$nct_id,"sd_age"]
trials$sd_method <- summary_age[trials$nct_id,"sd_method"]
stopifnot(all(is.na(trials$sd_age) | (is.finite(trials$sd_age) & trials$sd_age>=0)))
stopifnot(all(is.na(groups$sd_age) | (is.finite(groups$sd_age) & groups$sd_age>=0)))
# Review unusually large values without silently correcting registry entries.
groups$sd_review <- is.na(groups$sd_age) | groups$sd_age>30
trials$sd_review <- is.na(trials$sd_age) | trials$sd_age>30
print(table(trials$sd_method))
write.csv(trials[is.na(trials$mean_age),c("nct_id","official_title")],"data/age_review.csv",row.names=FALSE)
saveRDS(trials,"data/Rds/cancer_trial_characteristics_with_age.rds")
write.csv(groups,"data/age_by_group.csv",row.names=FALSE)
write.csv(trials[c("nct_id","mean_age","age_method","sd_age","sd_method","sd_review")],"data/mean_age.csv",row.names=FALSE)


library(tidyverse)
library(truncnorm)
library(ungroup)

source("scripts/04_age_data_functions.R")

estimate_age <- function(counts, lower, max_age = 90) {
  
  stopifnot(
    length(counts) == length(lower),
    length(lower) >= 2,
    all(diff(lower) > 0),
    all(counts >= 0),
    sum(counts) > 0,
    max_age >= max(lower),
    max_age <= 99)
  fit <- pclm(
    x = lower,
    y = counts,
    nlast = max_age - tail(lower, 1) + 1)
  age_props <- age_dist_estimator2(fitted(fit), lower[1])
  ages <- 0:99
  mean_age <- sum(ages * age_props)
  sd_age <- sqrt(sum((ages - mean_age)^2 * age_props))
  data.frame(
    n = sum(counts),
    mean_age = mean_age,
    sd_age = sd_age)
}

age_review <- read.csv("~/Desktop/aact_baseline_characteristics/data/mean_age.csv") %>% filter(sd_review)

# NCT00038727: All particpants at randomisation data used
# NCT00094497: Only age data on ctgov was aged over 18. Current methods require at least two categories. Primary publication used https://www.nejm.org/doi/full/10.1056/NEJMoa1200966 
fit_arm1 <- fit_median(18, 90, 51.9, 19, 76.2, NA, "FULL_RANGE", 151)
mean_1 <- etruncnorm(18, 90, fit_arm1$mu, fit_arm1$sigma)
sd_1 <- sqrt(vtruncnorm(18, 90, fit_arm1$mu, fit_arm1$sigma))
fit_arm2 <- fit_median(18, 90, 50.0, 18.8, 72.8, NA, "FULL_RANGE", 153)
mean_2 <- etruncnorm(18, 90, fit_arm2$mu, fit_arm2$sigma)
sd_2 <- sqrt(vtruncnorm(18, 90, fit_arm2$mu, fit_arm2$sigma))
mean_ovr1 <- (151*mean_1 + 153*mean_2)/(151+153)
sd_ovr1 <- sqrt(
  ((151-1)*sd_1^2 +
     (153-1)*sd_2^2 +
     151*(mean_1-mean_ovr1)^2 +
     153*(mean_2-mean_ovr1)^2) /
    (151+153-1))
# NCT00123487: Did not work as 1 particpant did not have age data reported. Decided to remove this participant
library(ungroup)
source("scripts/04_age_data_functions.R")
lower <- c(18, 21, 46, 66, 76)
arm1 <- c(5, 101, 143, 49, 8)
arm2 <- c(4, 83, 143, 65, 9)
total <- arm1 + arm2
results <- estimate_age(total, lower)
mean_ovr2 <- results$mean_age
sd_ovr2 <- results$sd_age
# NCT00382018: Only one age data on ctgov was aged over 55. Current methods require at least 2 categories. Number of people below 55 infered from total and number of people over 55
lower <- c(18, 55)
results <- estimate_age(c(564-333, 333),lower)
mean_ovr3 <- results$mean_age
sd_ovr3 <- results$sd_age
# NCT00400946: All patients are children (in the under 18 category). Primary publication has more granular age data (above 10 and over 10 so used this instead. https://www.thelancet.com/journals/lanonc/article/PIIS1470-2045(15)00363-0/abstract
lower <- c(0, 10)
results <- estimate_age(c(176, 55), lower, 18)
mean_ovr4 <- results$mean_age
sd_ovr4 <- results$sd_age
# NCT00553410: There seems to be a difference between the reported total of participants and the sum of the age categories. So used primary publication https://www.thelancet.com/journals/lanonc/article/PIIS1470-2045(17)30715-5/abstract median and IQR data 60 (54-67) and 60 (54-67)
# Median 60 (IQR 54–67)
fit_ovr5 <- fit_median(18, 90, 60, 54, 67, NA,"INTER_QUARTILE_RANGE", NA)
mean_ovr5 <- etruncnorm(18, 90, fit_ovr5$mu, fit_ovr5$sigma)
sd_ovr5 <- sqrt(vtruncnorm(18, 90, fit_ovr5$mu, fit_ovr5$sigma))
# NCT00617669 mean and sd inputted incorrectly, ctgov says mean 7.9 and sd of 67.6.
# NCT00617981 several people with missing age data n=5. Removed these participants
lower <- c(18, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85)
total <- c(17, 27, 43, 86, 107, 129, 89, 93, 67, 32, 6)
results <- estimate_age(total, lower)
mean_ovr6 <- results$mean_age
sd_ovr6 <- results$sd_age
# NCT00666978 age seems to be reported on ctgov, mean 46.5 and sd 11.3
# NCT00687102 everyone aged over 65 in the age categories. Found mean and sd reported from primary publication https://pmc.ncbi.nlm.nih.gov/articles/PMC2773473/. Mean 69.9 sd 4.2
# NCT01077518 dispersion parameter 62, which seems unplausibly large. Checked the primary publication, median 62 and range 21–87
fit_ovr7 <- fit_median(18, 90, 62, 21, 87, NA,"FULL_RANGE", 342)
mean_ovr7 <- etruncnorm(18, 90, fit_ovr7$mu, fit_ovr7$sigma)
sd_ovr7 <- sqrt(vtruncnorm(18, 90, fit_ovr7$mu, fit_ovr7$sigma))
# NCT01321554, field in ctgov says the geometric mean and standard derviation. Primary publication https://www.nejm.org/doi/full/10.1056/NEJMoa1406470 reports median only. Decided to use the reported geometric mean and standard devation to approximate arithmetic mean and sd.
# NCT01327885, field in ctgov also says gemtroc mean. Decided to use reported geometric mean and standard deciation to approximate arithmetic mean and sd.
# NCT01332968, age seems to be reported on ctgov, mean 58.5 and sd 11.9
# NCT01694966 primary publication reported mean 61.3 and standard deviation 6.7 https://www.gastrojournal.org/article/S0016-5085(19)30362-2/fulltext?referrer=https%3A%2F%2Fpubmed.ncbi.nlm.nih.gov%2F
# NCT01844986, problem has likely arisen because of the two different cohorts, the china cohort and the global cohort. Taken mean and sd from the global cohort 53.5 and 9.51
# NCT01874353, problem has likely arisen because of the two different cohorts, the china cohort and the global cohort. Taken mean and sd from the global cohort 56.9 and 9.09
# NCT01924533, several cohorts with age data published. Overall mean 57.2 and sd 11.52
# NCT01943409, no overall total published - just by arm.
mean_ovr8 <- (102*56.81 + 108*57.18)/(102+108)
sd_ovr8 <- sqrt(
  ((102-1)*14.06^2 +
     (108-1)*16.43^2 +
     102*(56.81-mean_ovr8)^2 +
     108*(57.18-mean_ovr8)^2) /
    (102+108-1))
# NCT02112656, ctgov says interquartile range although this seems unlikely as the IQR is very wide. I am going to assume this is an error as it would mean that 25% of participants were aged over 90 and 25% aged under 28. No primary publication was ever reported for the trial so no alternative to check.
fit_ovr9 <- fit_median(18, 90, 62, 28, 90, NA, "FULL_RANGE", 554)
mean_ovr9 <- etruncnorm(18, 90, fit_ovr9$mu, fit_ovr9$sigma)
sd_ovr9 <- sqrt(vtruncnorm(18, 90, fit_ovr9$mu, fit_ovr9$sigma))
# NCT02296125, problem has likely arisen because of the two different cohorts, the china cohort and the global cohort. Taken mean and sd from the global cohort 63.0 and 10.79
# NCT02542293, problem has likely arisen because of the two different cohorts, the china cohort and the global cohort. Taken mean and sd from the global cohort. Taken the median 64.0 and range 27-90 from the primary publication https://www.sciencedirect.com/science/article/pii/S1556086422018238
fit_ovr10 <- fit_median(18, 90, 64, 27, 90, NA, "FULL_RANGE", 823)
mean_ovr10 <- etruncnorm(18, 90, fit_ovr10$mu, fit_ovr10$sigma)
sd_ovr10 <- sqrt(vtruncnorm(18, 90, fit_ovr10$mu, fit_ovr10$sigma))
# NCT02763579, problem has likely arisen because of the two different cohorts, the china cohort and the global cohort. Taken mean and sd from the global cohort 63.7 and 8.9
# NCT03043872, problem has likely arisen because of the two different cohorts, the china cohort and the global cohort. Reconstructed age data from categorical data on the full cohort 
lower <- c(18, 50, 65, 75)
total <- c(62, 539, 316, 70)
results <- estimate_age(total, lower)
mean_ovr11 <- results$mean_age
sd_ovr11 <- results$sd_age
# NCT03434379, problem has likely arisen because of the two different cohorts, the china cohort and the global cohort. Taken mean and sd from the global cohort 63.4 and 11.6
# NCT03629886 (this trial should be removed as it is a vaccine trial), age data found from primary publication https://onlinelibrary.wiley.com/doi/10.1111/ajco.13833
# NCT03703297, age from primary publication (median and range reported seperately per arm) https://www.nejm.org/doi/abs/10.1056/NEJMoa2404873
fit_arm1 <- fit_median(18, 90, 62, 28, 84, NA, "FULL_RANGE", 264)
mean_1 <- etruncnorm(18, 90, fit_arm1$mu, fit_arm1$sigma)
sd_1 <- sqrt(vtruncnorm(18, 90, fit_arm1$mu, fit_arm1$sigma))
fit_arm2 <- fit_median(18, 90, 62, 28, 79, NA, "FULL_RANGE", 266)
mean_2 <- etruncnorm(18, 90, fit_arm2$mu, fit_arm2$sigma)
sd_2 <- sqrt(vtruncnorm(18, 90, fit_arm2$mu, fit_arm2$sigma))
mean_ovr12 <- (264*mean_1 + 266*mean_2)/(264+266)
sd_ovr12 <- sqrt(
  ((264-1)*sd_1^2 +
     (266-1)*sd_2^2 +
     264*(mean_1-mean_ovr12)^2 +
     266*(mean_2-mean_ovr12)^2) /
    (264+266-1))
# NCT04269200, problem has likely arisen because of the two different cohorts, the china cohort and the global cohort. Taken mean and sd from the global cohort 62.6 and 10.03
# NCT04305496, problem has likely arisen because of the two different cohorts, the china cohort and the global cohort. Taken mean and sd from the global cohort 58.0 and 11.59
# NCT06666556, reported least squares mean. Taken as an approximation to the arithmetic mean and standard deviation

# Further trials with unusual results NCT00471146, NCT04068103
# Both of these two trials had issues with the age categories, specifically the greater than or equal to. Code has very low sd as second category is taken as equal to
results <- estimate_age(c(382, 248), c(18, 65))
mean_ovr13 <- results$mean_age
sd_ovr13 <- results$sd_age
results <- estimate_age(c(284, 351), c(18, 60))
mean_ovr14 <- results$mean_age
sd_ovr14 <- results$sd_age

# NCT02754882, there seems to be an issue with this trial's overall sd. The individual arm sd's are less than half of the total. Decided to use the arm specific results
mean_ovr15 <- (384*60.0 + 379*60.2)/(384+379)
sd_ovr15 <- sqrt(
  ((384-1)*9.18^2 +
     (379-1)*8.95^2 +
     384*(60.0-mean_ovr15)^2 +
     379*(60.2-mean_ovr15)^2) /
    (384+379-1))

# NCT01772472, only two age categories, checked primary publication and reconstruction was far off
fit_arm1 <- fit_median(18, 90, 49, 23, 80, NA, "FULL_RANGE", 743)
mean_1 <- etruncnorm(18, 90, fit_arm1$mu, fit_arm1$sigma)
sd_1 <- sqrt(vtruncnorm(18, 90, fit_arm1$mu, fit_arm1$sigma))
fit_arm2 <- fit_median(18, 90, 49, 24, 79, NA, "FULL_RANGE", 743)
mean_2 <- etruncnorm(18, 90, fit_arm2$mu, fit_arm2$sigma)
sd_2 <- sqrt(vtruncnorm(18, 90, fit_arm2$mu, fit_arm2$sigma))
mean_ovr16 <- (743*mean_1 + 743*mean_2)/(743+743)
sd_ovr16 <- sqrt(
  ((743-1)*sd_1^2 +
     (743-1)*sd_2^2 +
     743*(mean_1-mean_ovr16)^2 +
     743*(mean_2-mean_ovr16)^2) /
    (743+743-1)
)

tibble(nct_id=c("NCT00038727",
                "NCT00094497",
                "NCT00123487",
                "NCT00382018",
                "NCT00400946",
                "NCT00553410",
                "NCT00617669",
                "NCT00617981",
                "NCT00666978",
                "NCT00687102",
                "NCT01077518",
                "NCT01321554",
                "NCT01327885",
                "NCT01332968",
                "NCT01694966",
                "NCT01844986",
                "NCT01874353",
                "NCT01924533",
                "NCT01943409",
                "NCT02112656",
                "NCT02296125",
                "NCT02542293",
                "NCT02763579",
                "NCT03043872",
                "NCT03434379",
                "NCT03629886",
                "NCT03703297",
                "NCT04269200",
                "NCT04305496",
                "NCT06666556",
                "NCT00471146",
                "NCT04068103",
                "NCT02754882",
                "NCT01772472"),
           mean_age=c(51,mean_ovr1,mean_ovr2,mean_ovr3,mean_ovr4,mean_ovr5,67.6,
                      mean_ovr6,46.5,69.9,mean_ovr7,61.9,55.7,58.5,61.3,53.5,
                      56.9,57.2,mean_ovr8,mean_ovr9,63.0,mean_ovr10,63.7,
                      mean_ovr11,63.4,23.1,mean_ovr12,62.6,58.0,56.42,
                      mean_ovr13,mean_ovr14,mean_ovr15,mean_ovr16),
           sd_age=c(11,sd_ovr1,sd_ovr2,sd_ovr3,sd_ovr4,sd_ovr5,7.9,sd_ovr6,11.3,
                    4.2,sd_ovr7,10.40,10.68,11.9,6.7,9.51,9.09,11.52,sd_ovr8,
                    sd_ovr9,10.79,sd_ovr10,8.9,sd_ovr11,11.6,1.7,sd_ovr12,10.03,
                    11.59,13.83,sd_ovr13,sd_ovr14,sd_ovr15,sd_ovr16))


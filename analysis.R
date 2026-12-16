# Load the data and check its size and columns
hf <- read.csv("C:/Users/admin/Desktop/Claude projects/heart_failure_clinical_records_dataset.csv")
dim(hf)
names(hf)

# Count missing values and deaths
colSums(is.na(hf))
table(hf$DEATH_EVENT, useNA = "always")

library(survival)

hf <- read.csv("C:/Users/admin/Desktop/Claude projects/heart_failure_clinical_records_dataset.csv")

# Check that time is positive and the event is coded 0/1
stopifnot(all(hf$time > 0), all(hf$DEATH_EVENT %in% c(0, 1)))

# Compare follow-up days for censored patients and deaths
tapply(hf$time, hf$DEATH_EVENT, summary)

# Kaplan-Meier estimate for all patients
km <- survfit(Surv(time, DEATH_EVENT) ~ 1, data = hf)
summary(km, times = c(30, 90, 180), extend = TRUE)

# Plot survival with its 95% confidence band
plot(km, conf.int = TRUE, mark.time = TRUE,
     xlab = "Days of follow-up", ylab = "Estimated survival probability",
     main = "Overall survival")

# Group ejection fraction using project-defined cutoffs
hf$ef_group <- cut(hf$ejection_fraction,
                   breaks = c(0, 30, 44, Inf),
                   labels = c("30 or lower", "31 to 44", "45 or higher"))
table(hf$ef_group, hf$DEATH_EVENT)

# Survival curve for each group
km_ef <- survfit(Surv(time, DEATH_EVENT) ~ ef_group, data = hf)
summary(km_ef, times = c(30, 90, 180), extend = TRUE)
plot(km_ef, col = 1:3, mark.time = TRUE,
     xlab = "Days of follow-up", ylab = "Estimated survival probability")
legend("bottomleft", levels(hf$ef_group), col = 1:3, lty = 1, bty = "n")

# Log-rank test: do the survival curves differ?
survdiff(Surv(time, DEATH_EVENT) ~ ef_group, data = hf)


# Use the highest ejection fraction group as the reference
hf$ef_group <- relevel(hf$ef_group, ref = "45 or higher")

# Fit the Cox model (creatinine is on a doubling scale)
cox <- coxph(Surv(time, DEATH_EVENT) ~ ef_group + age +
               log2(serum_creatinine) + serum_sodium, data = hf)
summary(cox)

# Check the proportional hazards assumption
cox.zph(cox)


# Split each patient's follow-up at day 30
hf_split <- survSplit(Surv(time, DEATH_EVENT) ~ ., data = hf,
                      cut = 30, episode = "period")
hf_split$period <- factor(hf_split$period,
                          labels = c("Days 0-30", "After day 30"))

# Indicators for the two lower ejection fraction groups
hf_split$ef_low <- as.integer(hf_split$ef_group == "30 or lower")
hf_split$ef_mid <- as.integer(hf_split$ef_group == "31 to 44")

# Separate ejection fraction effects in each period
cox_time <- coxph(Surv(tstart, time, DEATH_EVENT) ~
                    ef_low:strata(period) + ef_mid:strata(period) +
                    age + log2(serum_creatinine) + serum_sodium,
                  data = hf_split)
summary(cox_time)
cox.zph(cox_time)

# Refit the model using different split days
for (day in c(30, 60, 90)) {
  d <- survSplit(Surv(time, DEATH_EVENT) ~ ., data = hf,
                 cut = day, episode = "period")
  d$period <- factor(d$period, labels = c("early", "late"))
  d$ef_low <- as.integer(d$ef_group == "30 or lower")
  d$ef_mid <- as.integer(d$ef_group == "31 to 44")
  
  fit <- coxph(Surv(tstart, time, DEATH_EVENT) ~
                 ef_low:strata(period) + ef_mid:strata(period) +
                 age + log2(serum_creatinine) + serum_sodium, data = d)
  
  cat("\nSplit at day", day, "\n")
  ci <- summary(fit)$conf.int
  print(round(ci[grep("ef_low", rownames(ci)), c(1, 3, 4)], 2))
  print(cox.zph(fit))
}

dir.create("results", showWarnings = FALSE)

# Survival curve points by ejection fraction group
s <- summary(km_ef, censored = TRUE)
curves <- data.frame(group = sub("ef_group=", "", s$strata), day = s$time,
                     survival = s$surv, lower = s$lower, upper = s$upper,
                     at_risk = s$n.risk)
write.csv(curves, "results/survival_curves.csv", row.names = FALSE)

# Hazard ratios from the main time-split model
ci <- summary(cox_time)$conf.int
hr <- data.frame(term = rownames(ci), hazard_ratio = ci[, 1],
                 lower = ci[, 3], upper = ci[, 4])
write.csv(hr, "results/hazard_ratios.csv", row.names = FALSE)

# Start every curve at 100% on day 0
start <- data.frame(group = levels(hf$ef_group), day = 0, survival = 1,
                    lower = 1, upper = 1,
                    at_risk = as.vector(table(hf$ef_group)))
write.csv(rbind(start, curves), "results/survival_curves.csv", row.names = FALSE)

# Plain-language labels, in the same order as the model terms
hr$label <- c("Age (per year)", "Creatinine (per doubling)",
              "Sodium (per unit)",
              "EF 30 or lower, days 0-30", "EF 30 or lower, after day 30",
              "EF 31-44, days 0-30", "EF 31-44, after day 30")
write.csv(hr, "results/hazard_ratios.csv", row.names = FALSE)

hr$order <- c(5, 6, 7, 1, 2, 3, 4)
write.csv(hr, "results/hazard_ratios.csv", row.names = FALSE)

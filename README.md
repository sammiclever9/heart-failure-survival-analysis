# Heart-failure-survival-analysis
This project uses the free UCI Heart Failure Clinical Records dataset (299 patients, not used before).  The question is which clinical measures are associated with the risk of death during follow-up. We'll use R for Kaplan-Meier curves, Cox regression, assumption checks and a plain-language dashboard.

## Key findings

Among 299 patients with heart failure, 96 died during follow-up. Estimated survival was 76.3% at 90 days.

Patients with an ejection fraction of 30% or lower had a higher rate of death than those at 45% or higher, particularly later in follow-up. After day 30, the adjusted hazard ratio was 3.42 (95% CI 1.69 to 6.95). Older age and higher serum creatinine were also associated with a higher rate of death.

## Limitations

These are associations, not proof of cause. The ejection fraction cutoffs are project-defined, and the time split was chosen after viewing the survival curves. Its size depends on the split day, and some proportional hazards checks remained flagged. The model has not been validated on other patients, and the analysis assumes censoring is unrelated to risk of death.

## Dashboard
![Survival curves by ejection fraction and adjusted hazard ratios](figures/dashboard.png)

## Data
UCI Machine Learning Repository, Heart Failure Clinical Records (CC BY 4.0).
Save the CSV to data/raw/ before running analysis.R.

## Reproduce
Install the survival package if needed, then run analysis.R from the project folder.

### Heart Failure Survival Analysis

Analyzed follow-up data for 299 patients with heart failure (96 deaths)
using R and Power BI: Kaplan-Meier curves, Cox regression and
proportional hazards checks.

Ejection fraction of 30% or lower, compared with 45% or higher, was
associated with a higher rate of death after day 30 (adjusted HR 3.42,
95% CI 1.69 to 6.95). The time split was exploratory.

[Explore the project](https://github.com/sammiclever9/heart-failure-survival-analysis)

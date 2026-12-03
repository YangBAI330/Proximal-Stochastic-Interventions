# Job Corps randomized training extension

This application uses Job Corps replication data to estimate how a hypothetical lottery for additional first-year classroom training would change fourth-year arrests. The analysis includes all 4,000 trainees who recorded positive first-year training hours and examines how much of the estimated change operates through employment in year two. [Job Corps replication data](https://doi.org/10.7910/DVN/AJ7Q9B)

## Stochastic policy

A trainee with natural first-year training time $a$ is eligible if $800<a<\delta$ hours. The nine upper thresholds are 1,600, 1,650, 1,700, 1,750, 1,800, 1,850, 1,900, 1,950, and 2,000 hours. At each threshold, the probability $p$ of receiving an extension is 50%, 75%, or 90%.

**One extra training week equals 40 classroom hours.** Selected trainees draw **8, 12, or 16 extra weeks** with equal probability, adding **320, 480, or 640 hours**, respectively, to their natural hours. For an eligible trainee, each extension has probability $p/3$, and usual training has probability $1-p$. Ineligible trainees keep their natural hours. The upper threshold determines eligibility. A trainee’s final hours can exceed it.

Let $I_\delta(a)=\mathbf 1\{800<a<\delta\}$ and let $D_x$ denote a point mass at $x$ hours. The policy kernel is

$$
K_{\delta,p}(a,\cdot)
= (1-pI_\delta(a))D_a
+\frac{pI_\delta(a)}{3}\left(D_{a+320}+D_{a+480}+D_{a+640}\right).
$$

## Estimation and findings

The analysis uses the simulation study’s cross-fitted PDML estimator with regularized minimax outcome and treatment bridges. Within each of five outer folds, three-fold inner cross-validation selects the bridge penalties. [Simulation methods](../README.md#estimators)

Recruiter discussion time (`e12`, with a separate category for missing responses) serves as the treatment proxy $Z$. Pre-assignment arrest history (`i1`) serves as the outcome proxy $W$. Both bridges also use pre-exposure covariates, including age and education. Causal interpretation depends on the proximal identification assumptions.

Estimates measure the change in fourth-year arrests **per 100 trainees** relative to usual training, averaged over all 4,000 trainees. The indirect effect operates through the percentage of weeks employed in year two. The direct effect holds that percentage at its usual-training value.

Across all 27 combinations of eligibility threshold and extension probability, the pointwise 95% Wald intervals for the total and indirect effects lay below zero. The direct-effect interval included zero in every setting. With an upper threshold of 2,000 hours, 1,539 trainees were eligible. An extension probability of 75% gave the following estimates.

| Effect | Change in arrests per 100 trainees | 95% Wald CI |
|---|---:|---:|
| Total (PIE) | −0.638 | [−1.244, −0.033] |
| Indirect (PIIE) | −0.234 | [−0.447, −0.021] |
| Direct (PIDE) | −0.405 | [−1.022, 0.213] |

## Run and verify

From the repository root, run the following commands with R and `openxlsx` installed.

```sh
Rscript "run_real data.R"
Rscript "real data application/check_application.R"
```

The first command generates all 81 estimates and their intervals, along with eligibility counts, proxy information, and run settings, under `real data application/results/`. The second command refits the analysis using the published replication data and checks the latest local results against that fit.

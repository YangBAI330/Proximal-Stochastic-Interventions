# Proximal stochastic-intervention simulations

This R simulation compares how accurately four estimators recover the direct, indirect, and total effects of shifting a continuous treatment when a confounder is unobserved. It evaluates a proximal estimator that uses two observed proxies, a covariate-adjusted estimator, and two oracle benchmarks. The same proximal estimator is used in the [Job Corps application](real%20data%20application/README.md).

## Run the simulation

From the repository root, run the default study with R. Estimation uses base R, and the reporting step uses `openxlsx`.

```sh
Rscript run_simulation.R
```

The default study generates **1,000 independent datasets** for each combination of two scenarios and three sample sizes ($n=500$, $1{,}000$, and $2{,}000$), for **6,000 datasets** in total. Here $n$ is the number of observations in one dataset. The runner uses six workers and seed `304001`. Use `--workers 1` for serial execution.

To change the design, edit `simulation_settings` at the top of `run_simulation.R` and source the script in RStudio, or override individual settings from the command line. The first command below prints the resolved settings. The second runs just the nonlinear scenario at $n=500$.

```sh
Rscript run_simulation.R --dry-run
Rscript run_simulation.R --scenarios nonlinear --ns 500 --replications 100 --workers 1
```

## Data-generating processes

$A$ is the treatment, $M$ the mediator, and $Y$ the outcome. $X$ is an observed covariate and $U$ is an unobserved confounder. Both proxies measure $U$ with error. The treatment proxy $Z$ also affects $A$, and the outcome proxy $W$ also affects $Y$.

The two scenarios share the following structural equations. $U$ and all error terms are mutually independent standard normal variables.

$$
\begin{aligned}
X &= 0.5U + \sqrt{0.75}\,\varepsilon_X,\\
Z &= 0.3X + U + 0.5\varepsilon_Z,\\
W &= 0.3X + U + 0.5\varepsilon_W,\\
A &= 0.5X + 0.6U + 0.3Z + \varepsilon_A,\\
M &= 0.15A + 0.5U + 0.3X + \rho\{0.2\sin(A) + 0.3\sin(X)\} + \varepsilon_M,\\
Y &= 1 + 0.5A + 0.8M + 0.1A^2 + 0.5U + 0.2(U^2-1) + 0.2W + 0.3X\\
  &\quad + \rho\{0.3\sin(A) + 0.2\sin(M) + 0.2\sin(U)\} + \varepsilon_Y.
\end{aligned}
$$

The primary scenario (`dh_aligned`) sets $\rho=0$. Its mediator is linear in $A$, $U$, and $X$, and its outcome includes quadratic terms in $A$ and $U$. The nonlinear scenario (`nonlinear`) sets $\rho=1$, adding the sine terms to both the mediator and the outcome.

## Stochastic policy and causal effects

The intervention shifts each observation's natural treatment by an amount that depends on $X$, then adds independent Gaussian noise. With $\delta=0.5$, the conditional distribution is

$$
A_\delta \mid A,X \sim \mathcal{N}\!\left(A + \delta\,\operatorname{expit}(0.5X),\ (0.4\delta)^2\right).
$$

The proximal analysis compares three mean outcomes. Under the policy, the treatment and mediator both respond, giving $\psi=E[Y(A_\delta,M(A_\delta))]$. Changing treatment while holding the mediator at its natural value gives $\theta=E[Y(A_\delta,M)]$. The observed mean is $\mu=E[Y]$.

| Effect | Contrast | Interpretation |
|---|---|---|
| PIIE | $\psi-\theta$ | Indirect effect through the mediator |
| PIDE | $\theta-\mu$ | Direct effect with the mediator held at its natural value |
| PIE | $\psi-\mu$ | Total effect, the sum of PIIE and PIDE |

## Estimators

| Method | Implementation |
|---|---|
| PDML (`PDML_minimax_RKHS`) | Fits outcome and treatment bridges using $W$ and $Z$, respectively, with five-fold cross-fitting. |
| Oracle PDML (`Oracle_known_bridges`) | Evaluates the same proximal score using the bridges implied by the data-generating process. |
| DH (`DH2020_X`) | Fits the Díaz–Hejazi one-step estimator with a Gaussian randomized shift, adjusting for $X$. |
| Oracle DH (`Oracle_DH2020_U`) | Fits the same one-step estimator with $X$, $Z$, $W$, and the latent $U$ in the adjustment set. |

**Proximal estimation.** For $\psi$, the outcome bridge $h$ uses $(W,A,X)$ and the treatment bridge $q$ uses $(Z,A,X)$. Both also condition on $M$ for $\theta$. Each outer training fold combines quadratic features with a Nyström approximation to a Gaussian kernel on standardized inputs. For a training fold of size $N$, the kernel uses bandwidth 1.5 and $\lceil N^{0.35}\rceil$ landmarks. Three-fold inner cross-validation selects the penalty for each bridge from $\{0.001,0.1,10\}/N$ using held-out moment losses, with a critic penalty of 0.01. The fit uses only observed variables. [Feature maps](R/features.R) · [Minimax fitting](R/minimax.R)

On each held-out fold, PDML evaluates the score $K_\delta\hat h+\hat q(Y-\hat h)$, where $K_\delta\hat h$ averages the fitted outcome bridge over the policy. Paired differences of the scores give effect estimates and standard errors for two-sided 95% Wald intervals. The code integrates the fitted features analytically and uses deterministic Gaussian quadrature for the nonlinear oracle bridges. [Cross-fitting and inference](R/estimation.R) · [Known bridges and population effects](R/dgp.R)

<details>
<summary>Minimax bridge equations</summary>

Let $H$ and $F$ contain the outcome-bridge and treatment-bridge features in a training fold. Each feature set also serves as the critic for the other bridge. Define $B=F^\top H/N$, $c=F^\top Y/N$, and $d$ as the row average of the policy-integrated critic features $K_\delta H$. With $G_F=F^\top F/N+\gamma I$, $G_H=H^\top H/N+\gamma I$, and $P=\operatorname{diag}(0,1,\ldots,1)$, the fitted coefficients solve

$$
\begin{aligned}
(B^\top G_F^{-1}B+\lambda_h P)\hat\beta_h &= B^\top G_F^{-1}c,\\
(BG_H^{-1}B^\top+\lambda_q P)\hat\beta_q &= BG_H^{-1}d.
\end{aligned}
$$

The zero in $P$ leaves the bridge intercept unpenalized. The treatment bridge balances the observed critic features against their policy averages. [Ghassami et al. (2022)](https://proceedings.mlr.press/v151/ghassami22a.html)

</details>

**Díaz–Hejazi estimation.** The comparator redraws treatment conditional on its adjustment set, independently of the natural mediator given that set. Its one-step score accounts for estimation of the treatment distribution. The nonlinear mediator model includes $\sin(A)$ and $\sin(X)$ and integrates over treatment by Gaussian quadrature. Each estimator is evaluated against the causal effect of its own intervention. The redraw changes the nonlinear indirect and total effects slightly for DH with $X$ alone. [Comparator and target calculations](R/diaz_hejazi.R) · [Díaz and Hejazi (2020)](https://arxiv.org/abs/1901.02776)

| Scenario and method | True PIIE | True PIDE | True PIE |
|---|---:|---:|---:|
| Primary, all four methods | 0.030000 | 0.147873 | 0.177873 |
| Nonlinear, PDML and both oracles | 0.043582 | 0.165452 | 0.209035 |
| Nonlinear, DH with $X$ alone | 0.043337 | 0.165452 | 0.208789 |

## Simulation findings

All four methods returned valid effect estimates in all 6,000 datasets. The table gives the percentage of 95% intervals that covered the true effect across the 1,000 replications in each cell. Each entry is ordered **indirect / direct / total** (PIIE / PIDE / PIE).

| Scenario | Sample size | PDML | Oracle PDML | DH with $X$ | Oracle DH |
|---|---:|---|---|---|---|
| Primary | 500 | 93.8 / 92.7 / 90.7 | 95.3 / 94.2 / 94.1 | 47.2 / 65.9 / 0.0 | 94.7 / 93.6 / 95.4 |
| Primary | 1,000 | 92.5 / 93.5 / 92.9 | 94.1 / 95.0 / 94.3 | 21.5 / 47.5 / 0.0 | 93.6 / 95.2 / 93.3 |
| Primary | 2,000 | 94.5 / 93.5 / 93.3 | 95.1 / 93.4 / 94.2 | 6.1 / 24.1 / 0.0 | 94.2 / 92.8 / 95.2 |
| Nonlinear | 500 | 89.7 / 92.2 / 91.4 | 93.7 / 94.1 / 93.8 | 50.5 / 71.2 / 0.1 | 94.0 / 93.6 / 94.2 |
| Nonlinear | 1,000 | 94.0 / 93.7 / 93.3 | 94.3 / 94.5 / 95.7 | 25.5 / 52.3 / 0.0 | 94.0 / 94.6 / 94.8 |
| Nonlinear | 2,000 | 94.4 / 93.2 / 94.4 | 94.6 / 94.1 / 95.4 | 9.1 / 29.2 / 0.0 | 95.1 / 94.5 / 95.1 |

PDML coverage ranged from 89.7% to 94.5%. Coverage was lowest for the nonlinear indirect effect at $n=500$ and rose to 94.4% for that effect at $n=2{,}000$. Across both oracle benchmarks, coverage ranged from 92.8% to 95.7%. With 1,000 replications, the Monte Carlo standard error of a coverage estimate near 95% is about 0.7 percentage points.

PDML's root mean squared error for the total effect roughly halved as $n$ increased from 500 to 2,000. It fell from 0.0196 to 0.0096 in the primary scenario and from 0.0206 to 0.0100 in the nonlinear scenario. DH adjusting only for $X$ overestimated the total effect on average in all six cells. Only one of its 6,000 total-effect intervals covered the true value.

## Generated results and plots

Each default run writes a new subfolder under `results/` with the replication estimates and summaries of bias, root mean squared error, empirical standard deviation, average standard error, interval length, and coverage. Coverage uses valid estimates as its denominator. The summary also reports failures and a coverage measure that counts failures as misses.

After running the simulation locally, use `ggplot2` and `openxlsx` to plot the estimation errors. From the repository root, run

```sh
Rscript plot_residual_boxplots.R
```

The boxplots show each replication's estimated effect minus that method's true effect, with zero marked by a dashed line. By default the script reads the latest local simulation report and plots both scenarios at all three sample sizes. For a subset run, set `DGP_TO_PLOT` and `SAMPLE_SIZE_TO_PLOT` in the plotting script to match the available data. The `"linear"` selector corresponds to `dh_aligned`. Use `RESULTS_SUBFOLDER` to select a particular local run and `PLOT_Y_LIMITS` to zoom while keeping all finite valid estimates in the boxplot calculations. The script saves PNG and PDF figures under `output/plots/`.

To run the mathematical and end-to-end checks from the repository root, use `Rscript tests/run_tests.R`.

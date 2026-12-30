# DistFit

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25133494.svg)](https://doi.org/10.5281/zenodo.25133494)

fitting willingness-to-pay distributions to contingent valuation data in MATLAB.

DistFit estimates a parametric distribution of willingness to pay (WTP) by maximum likelihood from interval-valued responses (payment card, single- or double-bounded dichotomous choice), exact responses (open-ended questions) or any mix of the two. 23 distributions are available; their parameters can depend on covariates, and the model can have a mass at zero WTP through zero inflation, censoring at zero, or both.

**DistFit is for power users** who work with contingent valuation data: you code the answers as intervals, choose the distribution, the treatment of zeros and the parameters that depend on covariates, and compare the models. To see what it does, run `demo.m`, which fits 22 of the distributions to payment-card data.

## Requirements and installation

- MATLAB with the Statistics and Machine Learning Toolbox and the Optimization Toolbox.
- The folder of this repository and of the [czaj/Tools](https://github.com/czaj/Tools) repository on the MATLAB path, including `Tools/DERIVESTsuite` (`cprintf`, `rgb`, `pv`, `numdiff`, `outputf`, `CellColumnWidth`, `hessian`, `jacobianest`; `printOutputLinks` is used by `xlsResults` if it is there).
- Excel is not needed. Everything runs in batch mode (`matlab -batch`): there are no prompts, dialogs or figures.

## Usage

```matlab
Results = DistFit(INPUT, dist, b0)
```

- `INPUT` – structure with the data and options (below); `INPUT.bounds` is required.
- `dist` – distribution code (table below); default 0 (normal).
- `b0` – optional starting values (full parameter vector, order below); by default they come from fitting the distribution to the interval midpoints, and further runs from other starting values are made when the likelihood may have several maxima (see "Known limitations"). With `b0` there is one run, from `b0`.

`DistFit` prints the iterations of the optimizer and the results table and returns `Results`; it writes no file. `xlsResults` saves the table:

```matlab
Results = DistFit(INPUT, 11);                                          % lognormal
Results.OutputFile = xlsResults('DistFitLognormal.xls', Results.R_out); % prints "Results saved to: <full path>"
```

`demo.m` fits 22 of the distributions to the payment-card data in `data.mat` (a few minutes), prints a table comparing them (LL, AIC, BIC) and saves each results table as `DistFit<distribution>.xls` in the current folder.

## Coding the responses: `INPUT.bounds`

`INPUT.bounds` is an n x 2 matrix `[l u]`; each row is one respondent.

| Row | Meaning (continuous distributions) | Contribution to the likelihood |
|---|---|---|
| `l < u` | l ≤ WTP < u: the amount l is paid, u is not (payment card; "no" to a bid b is `[0 b]` or `[-Inf b]`, "yes" is `[b Inf]`) | probability F(u) − F(l) |
| `l = u = y` | WTP equal to y (open-ended answer) | density f(y) |
| `[-Inf u]` | WTP < u | F(u) |
| `[l Inf]` | WTP ≥ l | 1 − F(l) |
| `[0 0]` | WTP = 0 | see "Mass at zero" |

Intervals are closed on the left and open on the right: [l, u). For continuous distributions this matters only at zero, where the model can have a probability mass: a payment-card answer "0" coded `[0 5]` means 0 ≤ WTP < 5 and includes WTP = 0, as does "no" to a bid of 5 coded `[0 5]`. An exact zero (e.g. "not willing to pay anything") is `[0 0]`. If WTP is known to be positive (e.g. a "yes" to a separate question, followed by "0" on the card), the zero has to be excluded: code the lower bound as a small positive number, e.g. `[realmin 5]`. `[-Inf 0]` means WTP < 0 and does not include zero.

The discrete distributions (Poisson, negative binomial) follow the same rule on the integers: `[l u]` with l < u means ceil(l) ≤ WTP ≤ ceil(u) − 1, P = F(ceil(u) − 1) − F(ceil(l) − 1), so adjacent classes [0 5], [5 10], … do not overlap; `[y y]` is the probability of y (0 for non-integer y). A count "from 1 to 3" is `[1 4]`. A warning is shown for non-integer bounds.

### Examples

```matlab
% Payment card with amounts 0, 5, 10, 20, 50: the respondent marks the largest amount (s)he would pay.
% "0" -> [0 5], "5" -> [5 10], ..., "50" -> [50 Inf]. With a spike (or censoring at 0) the answer "0"
% includes WTP = 0; it also includes 0 < WTP < 5.
INPUT.bounds = [0 5; 5 10; 20 50; 50 Inf; 0 5];

% Zeros known from a separate question ("Would you pay anything?"): "no" -> [0 0]; a "yes" followed by
% "0" on the card -> [realmin 5] (WTP > 0, below 5).
INPUT.bounds = [0 0; realmin 5; 10 20];

% Single-bounded dichotomous choice with bid b: "yes" -> [b Inf], "no" -> [0 b] (WTP >= 0 assumed, and with
% a mass at 0 the zeros are included) or [-Inf b] (negative WTP allowed, distributions 0-6 without censoring).
u = bid; u(yes==1) = Inf;
INPUT.bounds = [bid.*(yes==1), u];   % [b Inf] or [0 b]

% Double-bounded: yes-yes [b_high Inf], yes-no [b b_high], no-yes [b_low b], no-no [0 b_low].

% Open-ended answers y: [y y] (density), with exact zeros [0 0].
INPUT.bounds = [y y];

% Models with a mass at zero
INPUT.Spike = 1;      % zero inflation (hurdle for distributions on positive values)
INPUT.Censor0 = 1;    % censoring at 0 (Kristrom spike model, Tobit); dist 0-6 only
                      % INPUT.Spike = 2 is the same as INPUT.Censor0 = 1 without zero inflation
Results = DistFit(INPUT, 1);   % logistic

% Fixing parameters at their starting values (e.g. covariates in mu only, logistic with X):
% b = [mu sigma, b_mu(X), b_sigma(X)]
INPUT.X = x; INPUT.BActive = [1 1 1 0];
INPUT.MaxIter = 1e4;  % more iterations (and 10 x MaxIter function evaluations)
```

The probabilities are not computed with any shift of the bounds and a probability that underflows to 0 is not replaced by a density: with `INPUT.RealMin = 1` (default) every contribution is floored at `eps` (2.2e-16) before taking the logarithm, and probabilities (not densities) are capped at 1.

## Mass at zero: `INPUT.Spike` and `INPUT.Censor0`

Two independent switches. F and f are the CDF and density of the latent WTP*, p the probability of a structural zero (p = 0 without `Spike`).

- `INPUT.Spike = 1` – **zero inflation** (spike): with probability p = Φ(b_spike + X·b_spike_X) WTP = 0, otherwise WTP comes from the distribution. With a distribution on positive values this is a hurdle model.
- `INPUT.Censor0 = 1` – **censoring at zero**: observed WTP = max(WTP*, 0), so P(WTP = 0) = F(0) (the spike model of Kriström 1997; Tobit with exact data). Only for distributions defined on the whole real line (`dist` 0–6); negative values (exact values below 0, intervals `[l u]` with u ≤ 0) are an error.
- `INPUT.Spike = 2` – shorthand for `Spike = 0` with `Censor0 = 1` (no extra parameter).
- `Spike = 1` with `Censor0 = 1` – zero inflation of a censored distribution: P(WTP = 0) = p + (1 − p)·F(0).

| Observation | No mass at 0 | `Spike = 1` | `Censor0 = 1` | `Spike = 1`, `Censor0 = 1` |
|---|---|---|---|---|
| `[0 0]` | f(0) | p | F(0) | p + (1 − p)·F(0) |
| `[l u]`, l ≤ 0 < u | F(u) − F(l) | p + (1 − p)·[F(u) − F(l)] | F(u) | p + (1 − p)·F(u) |
| `[l u]`, l > 0 or u ≤ 0 | F(u) − F(l) | (1 − p)·[F(u) − F(l)] | F(u) − F(l) (u ≤ 0: error) | (1 − p)·[F(u) − F(l)] |
| `[y y]`, y ≠ 0 | f(y) | (1 − p)·f(y) | f(y) (y < 0: error) | (1 − p)·f(y) |

With a discrete distribution and `Spike = 1` (zero-inflated Poisson or negative binomial) the same rules apply with f(0) = P(0): `[0 0]` gives p + (1 − p)·P(0), and p is added to the intervals with l ≤ 0 < u.

If the model has a mass at zero but no observation includes zero (no `[0 0]` and no interval with l ≤ 0 < u), DistFit shows a warning: the zeros are probably coded in a way that excludes them.

The spike index b_spike + X·b_spike_X is kept within ±8 for every observation (p between 6e-16 and 1 − 6e-16): beyond that its gradient vanishes and the optimizer could not return from p = 0. If the estimate sits at −8, the data do not call for a spike. When the zeros are coded in an interval [0 u), the spike and the distribution can both explain them, and the likelihood can have two maxima; if the spike vanishes in the first run, DistFit makes a second one from another starting value of the spike and keeps the better solution (not when `b0` is given).

## Distributions

| `dist` | Distribution | Parameters (in this order) | Support |
|---|---|---|---|
| 0 | Normal | mu, sigma | real line |
| 1 | Logistic | mu, sigma | real line |
| 2 | Extreme value (minimum) | mu, sigma | real line |
| 3 | Generalized extreme value | k, sigma, mu | depends on k |
| 4 | t location-scale | mu, sigma, nu | real line |
| 5 | Uniform | min, max | [min, max] |
| 6 | Johnson SU | gamma, delta, xi, lambda | real line |
| 10 | Exponential | mu | positive |
| 11 | Lognormal | mu, sigma | positive |
| 12 | Log-logistic | mu, sigma | positive |
| 13 | Weibull | A, B | positive |
| 14 | Rayleigh | B | positive |
| 15 | Gamma | a, b | positive |
| 16 | Birnbaum–Saunders | beta, gamma | positive |
| 17 | Generalized Pareto | k, sigma, theta | from theta |
| 18 | Inverse Gaussian | mu, lambda | positive |
| 19 | Nakagami | mu (≥ 0.5), omega | positive |
| 20 | Rician | s, sigma | positive |
| 21 | Johnson SB | gamma, delta, xi, lambda | (xi, xi + lambda) |
| 22 | Johnson SL | gamma, delta, xi, lambda | (xi, Inf) |
| 23 | Normal truncated at 0 | mu, sigma (of the untruncated normal) | [0, Inf) |
| 31 | Poisson | lambda | 0, 1, 2, … |
| 32 | Negative binomial | R, P | 0, 1, 2, … |

The parameterisations are those of MATLAB's `cdf`/`pdf`, except the Johnson family: z = gamma + delta·g((x − xi)/lambda) is standard normal, with g = asinh (SU), log (SL) and log(t/(1 − t)) (SB). For the lognormal and the log-logistic, mu and sigma are the location and scale of log(WTP); mu is negative when the median of WTP is below 1 (it is not restricted to positive values). In Johnson SL gamma and lambda are not separately identified, so lambda (and its covariates) is fixed at 1 unless `INPUT.BActive` says otherwise. The Nakagami is estimated with mu ≥ 0.5; MATLAB's functions allow any mu > 0. An estimate of exactly 0.5 lies on this bound: its standard error has no meaning, and a distribution with more mass near 0 would fit better. The uniform and Johnson SB supports are constrained to contain all finite bounds (`[l Inf]` only requires the support to reach above l, `[-Inf u]` to start below u); the same holds for the lower end of the Johnson SL support. With interval data this is a restriction: the support has to cover every interval that was observed, not only to overlap it. Exact zeros `[0 0]` in a model with `Spike = 1` (without `Censor0`) come from the spike and are not included in this constraint.

Scale and shape parameters are kept positive (and the support constraints imposed) for every observation, i.e. at every value of the covariates in the data. Each constraint is given to the optimizer once for each different row of `X` (once in a model without covariates). With the default options the optimizer works with −LL divided by the number of observations, and with the parameters in units that suit the data (WTP divided by a power of 10 that brings the s.d. of the interval midpoints to about 10, unless it is between 1 and 100 already; covariates with a root mean square above 316 or below 0.003 likewise), so the result does not depend on the currency or on the units of the covariates. The iterations and the results are shown for −LL and LL and in the units of the data.

## Options (`INPUT` fields)

| Field | Default | Meaning |
|---|---|---|
| `bounds` | – | n x 2 lower and upper bounds (above) |
| `X` | none | n x K covariates; each distribution parameter (and the spike) is b + X·b_X; rows with missing values are dropped |
| `NamesX` | 1..K | names of the covariates for the output (cell array of character vectors or string array) |
| `WT` | ones | observation weights (rescaled to mean 1) |
| `Spike` | 0 | 0 none, 1 zero inflation, 2 censoring at 0 (= `Censor0 = 1`) |
| `Censor0` | 0 | 1 censoring at 0 (`dist` 0–6) |
| `BActive` | all 1 | 0/1 for each parameter: 0 keeps the parameter at its starting value (s.e. and p-value NaN, not counted in AIC/BIC) |
| `ExpB` | all 0 | 0/1 for each parameter (row or column): 1 means the parameter enters as exp(b) (positivity without constraints). `Results.beta` and its standard error are then b, on the log scale (in the results table the parameter is called e.g. `log(sigma)`); automatic starting values are put on the log scale, starting values given in `b0` must be logs |
| `HessEstFix` | 3 | covariance matrix: 3 inverse of the observed Hessian (numerical); 2 BHHH (outer product of gradients, DERIVEST Jacobian); 1 BHHH (finite-difference Jacobian); 0 quasi-Newton approximation retained from `fmincon`: it depends on the path of the optimizer and can be wrong by an order of magnitude, so it is not for reported standard errors |
| `SimStats` | 0 | 1 computes descriptive statistics of the fitted WTP distribution, with standard errors and confidence limits (below) |
| `SimDraws` | 10000 | number of random draws of the parameters for `SimStats` (at least 100) |
| `RealMin` | 1 | 1 floors probabilities at `eps` before taking logs; 0 no floor |
| `Algorithm` | `'interior-point'` (`'sqp'` for Johnson SB/SL) | `fmincon` algorithm: `'interior-point'`, `'sqp'` or `'active-set'`; or `'search'` for `fminsearch` (unconstrained). `'trust-region-reflective'` is refused by `fmincon` for this problem (it needs a gradient and takes no inequality constraints). Other values give a warning and the default |
| `MaxIter` | 1000 | maximum number of iterations (function evaluations: 10 x MaxIter); with `fmincon` it is not used when `OptimOpt` is given |
| `OptimOpt` | – | `fmincon` options, replacing the defaults (also `MaxIter` and the tolerances) |

If the observed Hessian is not positive definite, BHHH is used instead (with a warning); `Results.HessEstFix` records the method actually used. If BHHH fails as well, the standard errors are Inf or NaN: the model is not identified, or an estimate lies at the limit of its range.

The parameter vector is ordered: distribution parameters, the spike (if `Spike = 1`), the coefficients of the covariates of the first distribution parameter, …, of the last distribution parameter, of the spike.

## Results

- `beta`, `std`, `pv`, `stars` – estimates, standard errors, p-values (two-sided z test) and significance stars (*** p < 0.01, ** p < 0.05, * p < 0.10).
- `fval` – log-likelihood; `AIC`, `AICc`, `BIC` – information criteria divided by n; `ModelDiagnostics` – [LL; AIC/n; BIC/n; n; k].
- `hess`, `ihess`, `HessEstFix` – the matrix used for the covariance, its inverse and the method.
- `b0`, `BActive`, `Spike`, `Censor0`, `RealMin` – starting values and model settings (`SpikeCensored` equals `Censor0` and is kept for older scripts); `flag`, `out` – optimizer exit flag and output (a warning is shown when the exit flag is ≤ 0); with `fmincon` also its `lambda` and `grad`.
- `R_out` – the results table as a cell array (for `xlsResults`).
- `stats`, `stats_out`, `SimDraws` – with `SimStats = 1`: statistics of the fitted distribution of observed WTP (covariates at their weighted means; with the structural zeros if `Spike = 1`, censored at 0 if `Censor0 = 1`). Columns: mean, s.d., median, quantiles 0.025, 0.1, 0.25, 0.33, 0.66, 0.75, 0.9, 0.975, P(WTP ≤ 0); with `Spike = 1` the spike probability (column 13); with a mass at 0 P(WTP = 0) (last column). They are computed for `SimDraws` (10 000) draws of the parameters from N(beta, ihess), for each draw from the formulas of the distribution (`SimStats_DistFit.m`), without random values of WTP. Rows:
  - value: the median over the draws;
  - s.e.: the standard deviation of the draws; for the mean and the s.d. half the distance between the 15.87% and the 84.13% quantile of the draws, which is the same if they are normally distributed (reason below);
  - limits: the 2.5% and the 97.5% quantile of the draws.

  **Infinite mean or s.d.** The mean is infinite for the generalized extreme value and generalized Pareto with k ≥ 1 and the log-logistic with sigma ≥ 1, and does not exist for the t location-scale with nu ≤ 1 (treated as infinite); the s.d. is infinite for k ≥ 0.5, sigma ≥ 0.5 and nu ≤ 2. Such draws are not left out but count as infinitely large. If only a part of the parameter draws is of this kind, the upper limit is `Inf` from 2.5% of the draws, the s.e. from 16% and the value from 50% (s.e. `NaN` from 84%); below these shares the numbers are finite and do not depend on how large the largest draws are. The standard deviation of the draws would then be infinite, or be set by a few draws and change from run to run by a factor of 2 and more, which is why it is not used for the mean and the s.d. Where the mean, or its s.e. or limit, is `Inf`, report the median.

  When the spike is weakly identified the draws of p are spread between 0 and 1 and their median can be far from the estimate. Parameter draws outside the parameter space (e.g. a negative scale) give no WTP and are left out of every statistic. The draws use MATLAB's global random number stream: call `rng` before `DistFit` for reproducible numbers.

`DistFit` itself writes no file and has no field for one. `demo.m` stores the path returned by `xlsResults` in `Results.<distribution>.OutputFile`.

## Saving the results: `xlsResults`

```matlab
file = xlsResults('DistFitNormal.xls', Results.R_out)
```

writes the table to an Excel file (`.xls` or `.xlsx`; a name without a folder is relative to the current folder, `.xls` is added to a name without an extension) and returns its full path. The last line it prints is

    Results saved to: C:\full\path\DistFitNormal.xls

(in the MATLAB desktop on Windows the path is a link that opens the file, if `printOutputLinks` of Tools is on the path). The file is written by MATLAB itself, so Excel is not needed and the function works in batch mode and on Linux and macOS. If the file exists, its first worksheet is cleared and written anew and other worksheets are kept. If the file cannot be written (the folder does not exist, the file is open in Excel) a warning `DistFit:xlsResults:WriteFailed` is given and `''` is returned. A third argument `UseExcel` (default: 1 in the MATLAB desktop on Windows, otherwise 0) sets the widths of columns A, C, G, K and a number format with four decimal places through Excel after writing; without it the numbers are stored with full precision and the columns have the width of their content.

## Known limitations

- Limits of a distribution: the t location-scale tends to the normal for nu → ∞, Johnson SU to the normal or to Johnson SL (lognormal), the normal truncated at 0 to the exponential (mu → −∞), the negative binomial to the Poisson, the Rician to the Rayleigh (s → 0). When the data are best described by such a limit, the estimates move along a ridge towards it: very large (or zero) parameter values with large standard errors, sometimes the iteration limit (exit flag 0, with a warning). The limiting distribution is then the model to report.
- `SimStats` draws the parameters from the normal approximation N(beta, ihess). With a weakly identified parameter (a standard error of the order of the estimate or larger, as on such a ridge or for a spike at −8) many draws are far from anything the data support, and the simulated statistics are meaningless.
- `SimStats`: the numbers depend on the random draws of the parameters. With the default of 10 000 draws the simulation error is about 1% for the standard errors, 0.01 standard errors for the values and 0.03 for the limits (with `SimDraws` = 1000 about 3%, 0.04 and 0.1); more for the upper limit of the mean of a heavy-tailed distribution (log-logistic with sigma near 1, generalized Pareto or generalized extreme value with k near 1).
- `SimStats` describes the distribution at the weighted means of the covariates, not the average of the respondents' distributions.
- `MaxIter` also sets the maximum number of function evaluations (10 x MaxIter); with many parameters it may bind first (exit flag 0, with a warning).
- Several local maxima: with `RealMin = 1` (default) an observation with a probability below `eps` contributes log(eps) and has no influence on the estimates, so a distribution that fits some observations badly (thin tails, skewed data) can accommodate them or give them up. If some observations are very unlikely at the solution (less than 1e-8 of the median probability or density), DistFit makes three more runs from other starting values and keeps the best solution; this finds the global maximum in most cases, not in all. Such a distribution still "converges": compare the log-likelihoods of several distributions. Johnson SU can have several maxima too: in 5 of 27 simulated data sets the log-likelihood was 0.2 to 2 below the best one found (in 3 with `INPUT.Algorithm = 'sqp'`), so compare a few starting values `b0`.
- Uniform, Johnson SB and SL: the support must contain every observed interval except exact zeros in a model with a spike (see "Distributions"). The standard errors of the parameters of the support, and of the threshold of the generalized Pareto when it is estimated at a class limit or at the smallest exact value, are not those of a regular maximum likelihood problem.
- With unequal weights BHHH standard errors (`HessEstFix = 1`, 2 or the automatic replacement of an observed Hessian that is not positive definite) are too small: the outer product contains the squared weights (0.97, 0.88 and 0.75 of the standard errors from the Hessian for weights with a coefficient of variation of 0.3, 0.6 and 1).
- Weights are not validated: negative weights are used as they are, and a missing weight stops `fmincon` with an unclear error. `X` must not contain a constant column (the constant is always in the model).

## Tests

`tests/run_tests.m` runs checks on simulated data: log-likelihood contributions against formulas written out by hand for every way of treating zeros, recovery of known parameters (lognormal hurdle, Kriström spike, Tobit, zero inflation with censoring, zero-inflated Poisson), invariance to the units of WTP, checks of the corrections listed below (`test_audit_fixes.m`, `test_audit_fixes2.m`), and optionally a regression test against another copy of DistFit:

```matlab
[T, allpass] = run_tests('path\to\Tools', 'path\to\copy\of\master', 'tests_log.txt')
```

The second and third arguments are optional; without a second copy the tests take about two minutes. In batch mode, from the DistFit folder:

    matlab -batch "addpath('tests'); [~,ok] = run_tests('path\to\Tools'); exit(double(~ok))"

## Changes in release 1.2.0 (December 2026)

Found in an audit of the package in which every distribution was fitted to simulated data of the usual kinds (open-ended answers, payment card, single- and double-bounded dichotomous choice, with and without zeros and covariates) and compared with MATLAB's own `fitdist` / `mle`, with a likelihood written out independently, and with a second numerical Hessian. What this means for results you already have is in the next section.

- **Standard errors.** The numerical derivatives (DERIVEST `hessian` and `jacobianest`) also evaluate the likelihood far from the estimates, where with `RealMin = 1` all contributions can sit at the floor log(eps). An exactly flat stretch on both sides of the estimate was taken for a zero derivative: the mixed second derivatives of that parameter were set to 0 and the default standard errors ignored its correlation with the other parameters. In the BHHH matrix of `HessEstFix = 2` many observations had zero scores. The derivatives are now taken from the likelihood without the floor, and the scores are checked against finite differences. The source of the defect in DERIVESTsuite is corrected in Tools as well; DistFit gives the right standard errors with the old and with the new version of Tools. A second defect concerned negative parameters: the steps of the numerical derivatives were at most 2 units for them, whatever their size, so that for a parameter such as mu = −36 000 (standard error 15 000) only rounding errors were left and its standard error was too small. When neither the Hessian nor BHHH is positive definite, `Results.HessEstFix` is now 1, the last method tried (before: 0, with the same Inf or NaN standard errors).
- **Optimizer.** With a positive exit flag and no warning the optimizer could stop far from the maximum:
  - Each constraint (sigma > 0 etc.) was given to `fmincon` once for every observation, and the interior-point barrier counted every copy. Each constraint is now passed once (with covariates: once for each different row of `X`, with a correspondingly smaller initial barrier parameter).
  - The objective was the sum over all observations, so that the first steps were as long as the trust region of `fmincon` allows, whatever the scale of the parameters, and could end where the likelihood is flat. With the default options the objective is now −LL per observation; the iterations are still shown for −LL.
  - Generalized Pareto: with the threshold at a class limit (it starts at 0) or at the smallest exact value the optimizer could not move, although k and sigma were not at their maximum. They are now estimated for that threshold and another run starts from there.
  - The optimizer hardly moved parameters measured in thousands or millions (amounts in currencies with small units, covariates such as income) and stopped near the starting values, up to hundreds of log-likelihood points below the maximum. It now works in units that suit the data (see "Distributions").
  - With `Spike = 1` the exact zeros `[0 0]` forced the support of the uniform, Johnson SB and Johnson SL to include 0, although they come from the spike. They no longer do.
  - Starting values: nu of the t location-scale is at most 10 (the midpoints of intervals have no tails), the support of the uniform starts strictly around the data, and the negative binomial has starting values when the midpoints are not overdispersed (DistFit stopped with "The parameter R must be a positive finite numeric scalar").
  - Local maxima: the likelihood of a model with a spike, or of a distribution that fits some observations badly, can have several (see "Mass at zero" and "Known limitations"). DistFit now makes extra runs from other starting values when the spike vanishes and when some observations are very unlikely under the fitted distribution, and keeps the best solution.

  In 558 simulated data sets with the right distribution (23 distributions, nine kinds of data, n = 300) the log-likelihood reached was more than 0.01 below the best one found in 75 before and in 7 now (5 of them Johnson SU, by 0.2 to 2); in 118 fits of distributions to data that they do not fit, in 25 before and in 1 now (by 0.0102). Where the maximum was reached before, the estimates do not change.
- **Upper tail.** Interval probabilities in the upper tail were computed as F(u) − F(l) with both close to 1, which leaves steps of 1.1e-16: probabilities below 1e-10 were a staircase in the parameters and those below 1e-16 zero. The optimizer stalled on observations that a thin-tailed distribution fits badly (normal, Rayleigh, Rician on skewed data), at points that were not maxima. They are now computed from upper-tail probabilities, and exact counts from the pmf. Log-likelihoods of such fits change (demo data: Rayleigh −6229.2 → −6220.0, Rician −6253.5 → −6220.0); contributions above 1e-9 are unchanged.
- **Negative binomial:** interval probabilities are computed from the incomplete beta function. `nbincdf` of the Statistics Toolbox adds up a table of max(x) by n probabilities for the lower tail, so that with upper bounds in the thousands (incomes) one evaluation of the likelihood took seconds and an estimation hours. The values are the same (to 1e-12).
- **Log-logistic:** mu was constrained to be positive, so the median of WTP could not be below 1 and the fit depended on the units of WTP. The constraint is removed.
- **`ExpB`** was ignored (with a warning) unless given as a row without `b0` or as a column with `b0`, and the automatic starting values were not put on the log scale (sigma = 30 started at exp(30), where the likelihood is flat, and the optimizer stopped there). Both corrected.
- **Input:** `NamesX` as a string array, `MaxIter = []`, and bounds, `X` or weights of class single or integer stopped with an error; they are accepted now.
- **Warnings:** "observations not consistent with the distribution type" was shown for generalized Pareto and Johnson SB with negative bounds and for zero counts with Poisson and negative binomial; no longer. Two warnings of MATLAB (`stats:gevfit:ConvergedToBoundary`, `stats:mlecov:NonPosDefHessian`) stayed switched off for the rest of the session; their state is now put back.
- **`SimStats`:** the mean of WTP was too low for distributions with a heavy right tail, because the mean of 1000 random values misses the rare large ones (data of `demo.m`: log-logistic 47 instead of 60, generalized extreme value 51 instead of 77); it is now computed from the exact mean. The s.d., median, quantiles and probabilities are computed from the distribution too, and so are all standard errors and limits: they contained the noise of the 1000 random values of WTP and were too large (see "Results estimated with earlier versions"). The s.e. of the mean and of the s.d. is now half the distance between the 15.87% and the 84.13% quantile of the parameter draws instead of their standard deviation (see "Results"). The number of draws of the parameters is an option now, `SimDraws`, with the default 10 000 (before: always 1000). No random values of WTP are drawn any more, so models estimated one after another without a new `rng` get other draws of the parameters than before. Parameter draws outside the parameter space were counted as draws without zeros in P(WTP ≤ 0) and P(WTP = 0), and for the truncated normal draws with sigma ≤ 0 gave negative WTP.
- **Results table:** the parameters of the inverse Gaussian were called k and sigma instead of mu (the mean) and lambda (the shape), and a parameter with `ExpB = 1` had the name of the parameter although its logarithm is reported (now e.g. `log(sigma)`).
- **Johnson SL** with an estimated or covariate-dependent lambda stopped with "Input must be real and full" when the standard errors were computed.
- **`xlsResults`** needed Excel (without it `demo.m` stopped after all estimations), and where Excel uses a decimal point its number format `0,0000` displayed every number wrongly (3.14 as "0,0003"). It now writes the file itself, returns the full path and prints `Results saved to: <path>`; the formatting through Excel is optional and uses the decimal separator of Excel. `demo.m` runs in batch mode.
- `demo.m` prints a table comparing the distributions and is valid UTF-8; `help DistFit` describes the inputs and outputs; `AGENTS.md` has instructions for AI coding agents.

## Results estimated with earlier versions

**Standard errors.** All versions from 5 February 2017 (commit 72120b2, which introduced `RealMin` with the default 1) to 21 December 2026 (77009ff, release 1.1.0) are concerned, with the default options (`HessEstFix = 3`, `RealMin = 1`) and DERIVESTsuite from a version of Tools older than its correction in December 2026. A standard error is wrong if moving some parameter by 12.5 to 100 times its value, up and down, leaves every observation with a probability or density below `eps`, and this parameter is correlated with another one. The estimates and the log-likelihood are not affected. Reported divided by right standard errors in two independent sets of simulations (646 and 632 data sets, version of 21 December 2026, all distributions, coefficient of variation of WTP 0.1 to 1, n = 400 to 800, Rician 150 and 400):

| Data | Distribution | Reported / right | With a covariate |
|---|---|---|---|
| any, also payment card and dichotomous choice | negative binomial with P above 0.074, i.e. the variance of WTP below 13.5 times its mean | 0.10 to 0.94 | 0.05 to 0.94 |
| exact values, or classes none of which is open (`[l Inf)`, `[-Inf u)`) | gamma with a shape above about 4 | 0.12 to 0.35 | 0.06 to 0.6 |
| the same | Rician | 0.39 to 0.99 | 0.3 to 0.96 |
| the same | Johnson SU, SL, SB, for some parameter values | 0.05 to 0.95 | 0.001 to 0.98; Johnson SU also with an open class |
| the same | extreme value; generalized extreme value with k < 0 | 0.90 to 0.98 | 0.32 to 0.99 |
| the same | normal, logistic, lognormal, log-logistic, Birnbaum–Saunders, Poisson, truncated normal | 1 | 0.33 to 0.39 for the constant and the slope if the covariate is not centred (here age, with a mean of 2.7 times its s.d.) |
| any | generalized extreme value with k > 0, t location-scale, Weibull, exponential, Rayleigh, generalized Pareto, inverse Gaussian, Nakagami | 1 | 1 |
| payment card or dichotomous choice with at least one answer in an open interval, unless the lowest and the highest class happen to have the same number of answers | all, except the negative binomial and Johnson SU with covariates | 1 | 1 |

The affected standard errors are too small, never too large. The smaller the dispersion of WTP relative to its mean, the more models are affected. The simulated statistics of `SimStats` (standard errors and limits of the mean and median WTP) use the same covariance matrix: in the same data the standard error of mean WTP was 1.3 to 1.4 times the right one for the gamma, negative binomial, Johnson SU and SL (the estimates of these models are correlated so that errors cancel in the mean), and 0.86 to 0.91 of it for the extreme value. `HessEstFix = 2` (BHHH), which was also used automatically when the Hessian was not positive definite (`WARNING: AVC is not positive semi-definite - trying a different Hessian approximation method`), was wrong in either direction, also with payment-card data, for all distributions except the normal, logistic, exponential, Rayleigh and generalized Pareto (from 0.01 to 30 times the right value). `HessEstFix = 1` and `RealMin = 0` were right.

A stored result with the default options is affected if its Hessian has an element of exactly 0 between two estimated parameters:

```matlab
H = Results.hess; a = diag(H) ~= 0; H = H(a,a);        % fixed parameters have zero rows
affected = any(H(triu(true(size(H)),1)) == 0)
Results2 = DistFit(INPUT, dist, Results.beta);          % this version, started at the stored estimates
```

(An element can also be 0 for a reason, e.g. between the spike and the parameters of the distribution when the zeros are coded `[0 0]`; then the standard errors do not change.) In the simulated data this test found all 80 wrong results of the version of 21 December 2026 and all 63 of that of 13 December (apart from the uniform and Johnson SB with open intervals, whose estimates were wrong as well, see below), and in the second set 138 of 140 (the other two: Johnson SB with the lower end of the support forced to 0, see below). The test applies to the observed Hessian: if BHHH was used instead (`Results.HessEstFix` is 2, or the output has the warning quoted above), estimate the model again. If only the table was kept, estimate the model again when it falls under one of the first six rows.

The test does not find a second defect, of all versions since October 2016: the standard error of a **negative parameter** is too small if it is large in absolute terms (by about 1% at 1 500, 40% at 15 000), together with those of the parameters correlated with it. This concerns WTP in thousands and more with a negative mu (truncated normal, models with censoring at 0), xi of a Johnson distribution or coefficient of a covariate, and in any units a truncated normal with a very large negative mu. Estimate such models again.

**Estimates and log-likelihoods.** Other defects did change estimates, in all versions since March 2016 (d4c1f78, constrained optimization): the optimizer stopped below the maximum with a positive exit flag and no warning (see "Optimizer" above). In simulated data this happened

- when the distribution was the right one: for the t location-scale, Johnson SU and the generalized Pareto with every kind of data (the last one in 10 of 15 data sets, by up to 87 log-likelihood points); for the lognormal, Birnbaum–Saunders and generalized extreme value with single-bounded dichotomous choice (generalized extreme value also with double-bounded); now and then for the extreme value, negative binomial and gamma with single-bounded dichotomous choice, the uniform with a covariate and the truncated normal with a spike;
- when the distribution did not fit the data (thin tails on skewed data): for the normal, extreme value, Rayleigh and Rician, where one of several local maxima was reported.

On the data of `demo.m` the log-likelihood of the t location-scale is −5353.0 (before: −5970.9), of Johnson SU −4836.5 (−6109.7), of the inverse Gaussian −4840.3 (−5016.8), of the Rayleigh and the Rician −6220.0 (−6229.2 and −6253.5). Signs of such a result are parameters of 1e5 and more, standard errors that are 0 or NaN, and a log-likelihood lower than that of a similar distribution. The test is to estimate the model again without starting values: `Results2 = DistFit(INPUT, dist); Results2.fval > Results.fval + 0.01`. The log-logistic with a median of WTP below 1 and models with `ExpB` were wrong as described above; with amounts in thousands or millions any distribution could stop near its starting values; with `Spike = 1` and exact zeros `[0 0]` the uniform, Johnson SB and Johnson SL were wrong if the lower end of the support was estimated at 0 although no positive WTP was near 0; the truncated normal, and the uniform and Johnson SB with open intervals, were wrong before 21 December 2026 (next section).

**Mean WTP from `SimStats`** was too low for a log-logistic with sigma above about 0.5 and for a generalized extreme value or generalized Pareto with k above about 0.5 (by 20% at sigma = 0.8, by a third at k = 0.86); the estimates are right, and `DistFit(INPUT, dist, Results.beta)` with `SimStats = 1` gives the mean. For the truncated normal a negative lower limit of the mean, or P(WTP ≤ 0) above 0, shows that the standard errors and limits of all statistics are wrong. In tables of the inverse Gaussian "k" is mu (the mean) and "sigma" is lambda (the shape).

**Standard errors and limits from `SimStats`** of the mean, s.d., median and quantiles of WTP are too large in all versions before 25 December 2026, with any options and any data. The statistics of each parameter draw were computed from 1000 random values of WTP, and the sampling error of these values was added to the uncertainty of the estimates. With n respondents whose answers are exact amounts or narrow classes, the s.e. of the mean is about sqrt(1 + n/1000) times the right one: 1.2 times for n = 500, 1.4 for n = 1000, 1.7 for n = 2000. The factor is smaller when the answers carry less information about WTP (dichotomous choice), larger for the median and the quantiles (for the median of a normal distribution sqrt(1 + 1.6 n/1000)) and larger for the mean of a heavy-tailed distribution, where it also changed from run to run. The estimates, their standard errors and the log-likelihoods are not affected (for the values of the mean see the previous paragraph). Confidence intervals were too wide and tests too cautious: what was significant remains so, and differences between samples or treatments that were not significant may be. The right numbers do not need a new estimation: `INPUT.SimStats = 1; Results2 = DistFit(INPUT, dist, Results.beta)` starts at the maximum and takes seconds. In versions of 26 February to 26 March 2016 (31e621d to 5b2bf45) these rows contained only the noise, whatever the uncertainty of the estimates.

## Changes in the zero-mass revision

- Zeros: `INPUT.Censor0` added; `Spike` and `Censor0` combine. `Spike = 2` is kept as a shorthand. With a mass at 0 an exact zero `[0 0]` is a probability (before: spike probability plus the density at 0). The spike is added, as before, to the intervals [l, u) with l ≤ 0 < u, so scripts with zeros in `[0 b]` work unchanged; with `Censor0` such an interval now also includes F(0) (`Spike = 2` before: F(b) − F(0)).
- Intervals are [l, u) for all distributions (on the integers for the discrete ones); before, `x - eps` in the CDF made the discrete case depend on the values (e.g. [1 3] included 1, [3 5] excluded 3), and a zero interval probability was replaced by a density.
- `SimStats`: the spike probability of each parameter draw is applied to its own WTP draws (before, its uncertainty was not propagated); P(WTP = 0) reported for models with a mass at 0; the spike probability column reports the median over the draws like the other columns (before: the mean); the truncated normal was simulated as truncated at mu instead of 0.
- Corrections: one-parameter distributions (exponential, Rayleigh, Poisson) stopped with an error after `INPUT.BActive` was added (78fdfa8); the inverse Gaussian failed with parameters given per observation; densities above 1 were capped at 1 (exact data in small units); uniform and Johnson SB replaced upper bounds Inf by the largest finite bound (turning `[l Inf]` into an exact value when l was that bound); truncated normal CDF and density (the argument was standardised twice, and 0/0 far in the tail); uniform upper support constraint (max ≥ −u instead of max ≥ u); Johnson SB support constraint (lambda ≥ u − l instead of xi + lambda ≥ u); Johnson SL identification; `JohnsonRND('SL')` ignored lambda; constraints with `ExpB` were imposed on b instead of exp(b); support constraints with lower bound −Inf were infeasible; `fminsearch` always reported BHHH standard errors; the spike starting value; a fourth input argument silently reset the distribution to normal.

## How to cite

Mikołaj Czajkowski, Ewa Zawojska. *DistFit: fitting willingness-to-pay distributions to contingent valuation data in MATLAB*. Zenodo, [doi:10.5281/zenodo.25133494](https://doi.org/10.5281/zenodo.25133494). Source code: [czaj/DistFit](https://github.com/czaj/DistFit). This DOI covers all versions and resolves to the latest one; the DOI of each release is listed on its Zenodo page. Cite the release you used, or give the commit permalink if you used code between releases.

- **Inference from interval-valued willingness-to-pay data, including alternative distributional assumptions.** Czajkowski et al. (2024). [On the inference about a willingness-to-pay distribution using contingent valuation data](https://doi.org/10.1016/j.ecolecon.2024.108207).

- **Spike model (censoring at zero, `INPUT.Censor0`).** Kriström (1997). Spike models in contingent valuation. *American Journal of Agricultural Economics* 79(3): 1013–1023.

- **Truncated normal simulation in trandn.m.** Botev (2017). [The Normal Law Under Linear Restrictions: Simulation and Estimation via Minimax Tilting](https://doi.org/10.1111/rssb.12162).

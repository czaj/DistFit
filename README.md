# DistFit

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25133494.svg)](https://doi.org/10.5281/zenodo.25133494)

fitting willingness-to-pay distributions to contingent valuation data in MATLAB.

DistFit estimates a parametric distribution of willingness to pay (WTP) by maximum likelihood from interval-valued responses (payment card, single- or double-bounded dichotomous choice), exact responses (open-ended questions) or any mix of the two. 22 distributions are available; their parameters can depend on covariates, and the model can have a mass at zero WTP through zero inflation, censoring at zero, or both.

## Requirements and installation

- MATLAB with the Statistics and Machine Learning Toolbox and the Optimization Toolbox.
- The folder of this repository and of the [czaj/Tools](https://github.com/czaj/Tools) repository on the MATLAB path, including `Tools/DERIVESTsuite` (`cprintf`, `rgb`, `pv`, `numdiff`, `outputf`, `CellColumnWidth`, `hessian`, `jacobianest`).

## Usage

```matlab
Results = DistFit(INPUT, dist, b0)
```

- `INPUT` – structure with the data and options (below); `INPUT.bounds` is required.
- `dist` – distribution code (table below); default 0 (normal).
- `b0` – optional starting values (full parameter vector, order below); by default they come from fitting the distribution to the interval midpoints.

`demo.m` fits all distributions to the payment-card data in `data.mat`.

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
INPUT.bounds = [bid.*(yes==1), bid.*(yes==0) + Inf*(yes==1)];   % [b Inf] or [0 b]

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

The spike index b_spike + X·b_spike_X is kept within ±8 for every observation (p between 6e-16 and 1 − 6e-16): beyond that its gradient vanishes and the optimizer could not return from p = 0. If the estimate sits at −8, the data do not call for a spike.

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
| 19 | Nakagami | mu, omega | positive |
| 20 | Rician | s, sigma | positive |
| 21 | Johnson SB | gamma, delta, xi, lambda | (xi, xi + lambda) |
| 22 | Johnson SL | gamma, delta, xi, lambda | (xi, Inf) |
| 23 | Normal truncated at 0 | mu, sigma (of the untruncated normal) | [0, Inf) |
| 31 | Poisson | lambda | 0, 1, 2, … |
| 32 | Negative binomial | R, P | 0, 1, 2, … |

The parameterisations are those of MATLAB's `cdf`/`pdf`, except the Johnson family: z = gamma + delta·g((x − xi)/lambda) is standard normal, with g = asinh (SU), log (SL) and log(t/(1 − t)) (SB). In Johnson SL gamma and lambda are not separately identified, so lambda (and its covariates) is fixed at 1 unless `INPUT.BActive` says otherwise. The uniform and Johnson SB supports are constrained to contain all finite bounds (`[l Inf]` only requires the support to reach above l, `[-Inf u]` to start below u).

## Options (`INPUT` fields)

| Field | Default | Meaning |
|---|---|---|
| `bounds` | – | n x 2 lower and upper bounds (above) |
| `X` | none | n x K covariates; each distribution parameter (and the spike) is b + X·b_X; rows with missing values are dropped |
| `NamesX` | 1..K | names of the covariates for the output |
| `WT` | ones | observation weights (rescaled to mean 1) |
| `Spike` | 0 | 0 none, 1 zero inflation, 2 censoring at 0 (= `Censor0 = 1`) |
| `Censor0` | 0 | 1 censoring at 0 (`dist` 0–6) |
| `BActive` | all 1 | 0/1 for each parameter: 0 keeps the parameter at its starting value (s.e. and p-value NaN, not counted in AIC/BIC) |
| `ExpB` | all 0 | 0/1 for each parameter: 1 means the parameter enters as exp(b) (positivity without constraints) |
| `HessEstFix` | 3 | covariance matrix: 3 inverse of the observed Hessian (numerical); 2 BHHH (outer product of gradients, DERIVEST Jacobian); 1 BHHH (finite-difference Jacobian); 0 approximation retained from `fmincon` |
| `SimStats` | 0 | 1 simulates descriptive statistics of the fitted WTP distribution (below) |
| `RealMin` | 1 | 1 floors probabilities at `eps` before taking logs; 0 no floor |
| `Algorithm` | `'interior-point'` (`'sqp'` for Johnson SB/SL) | `fmincon` algorithm, or `'search'` for `fminsearch` (unconstrained) |
| `MaxIter` | 1000 | maximum number of iterations (function evaluations: 10 x MaxIter) |
| `OptimOpt` | – | `fmincon` options, replacing the defaults |

If the observed Hessian is not positive definite, BHHH is used instead (with a warning); `Results.HessEstFix` records the method actually used.

The parameter vector is ordered: distribution parameters, the spike (if `Spike = 1`), the coefficients of the covariates of the first distribution parameter, …, of the last distribution parameter, of the spike.

## Results

- `beta`, `std`, `pv`, `stars` – estimates, standard errors, p-values (two-sided z test) and significance stars (*** p < 0.01, ** p < 0.05, * p < 0.10).
- `fval` – log-likelihood; `AIC`, `AICc`, `BIC` – information criteria divided by n; `ModelDiagnostics` – [LL; AIC/n; BIC/n; n; k].
- `hess`, `ihess`, `HessEstFix` – the matrix used for the covariance, its inverse and the method.
- `b0`, `BActive`, `Spike`, `Censor0` – starting values and model settings; `flag`, `out` – optimizer exit flag and output (a warning is shown when the exit flag is ≤ 0).
- `R_out` – the results table as a cell array (for `xlsResults`).
- `stats`, `stats_out` – with `SimStats = 1`: 1000 draws of the parameters from N(beta, ihess), each with 1000 draws of WTP (covariates at their weighted means; structural zeros with the spike probability of each draw; censoring at 0 if `Censor0 = 1`). Columns: mean, s.d., median, quantiles 0.025, 0.1, 0.25, 0.33, 0.66, 0.75, 0.9, 0.975, P(WTP ≤ 0); with `Spike = 1` the spike probability (column 13); with a mass at 0 P(WTP = 0) (last column). When the spike is weakly identified the draws of p are spread between 0 and 1 and their median can be far from the estimate. Rows: median over the parameter draws, their s.d. (s.e.), 2.5% and 97.5% quantiles.

## Known limitations

- Johnson SU: the likelihood has ridges (the normal distribution is its limit) and the optimizer can stop far out on one, below the log-likelihood of the normal model; try other starting values (`b0`).
- `SimStats` describes the distribution at the weighted means of the covariates, not the average of the respondents' distributions.
- `MaxIter` also sets the maximum number of function evaluations (10 x MaxIter); with many parameters it may bind first (exit flag 0, with a warning).
- `xlsResults` (used by `demo.m`) writes Excel files through Excel (COM) and sets a number format with a decimal comma.

## Tests

`tests/run_tests.m` runs checks on simulated data: log-likelihood contributions against formulas written out by hand for every way of treating zeros, recovery of known parameters (lognormal hurdle, Kriström spike, Tobit, zero inflation with censoring, zero-inflated Poisson), invariance to the units of WTP, checks of the corrections listed below, and optionally a regression test against another copy of DistFit:

```matlab
run_tests('path\to\Tools', 'path\to\copy\of\master', 'tests_log.txt')
```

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

# Instructions for AI coding agents working with DistFit

DistFit (MATLAB) fits a parametric distribution of willingness to pay (WTP) by maximum likelihood to
interval responses (payment card, dichotomous choice), exact responses (open-ended) or a mix, with an
optional mass at zero (zero inflation, censoring at zero) and covariates of every distribution parameter.
`README.md` is the reference for the coding of the responses, the 23 distributions, the options and the
fields of the result; read it before you write a model.

## What you need

- MATLAB with the Statistics and Machine Learning Toolbox and the Optimization Toolbox.
- On the MATLAB path: this folder and, from [czaj/Tools](https://github.com/czaj/Tools), the Tools folder and
  `Tools/DERIVESTsuite` (DistFit calls `cprintf`, `rgb`, `pv`, `numdiff`, `outputf`, `CellColumnWidth`,
  `hessian`, `jacobianest`; `printOutputLinks` is used if it is there). Nothing else.
- No Excel, no desktop, no parallel pool, no GPU. Everything runs under `matlab -batch`; there are no prompts,
  dialogs or figures.

## Minimal example (runs in batch mode)

```matlab
addpath('C:\path\to\DistFit', 'C:\path\to\Tools', 'C:\path\to\Tools\DERIVESTsuite');
rng(1);                                         % SimStats draws random numbers
wtp   = lognrnd(3, 0.8, 500, 1);                % simulated WTP
cuts  = [0 5 10 20 50 100 Inf];                 % payment card: the largest amount still paid is marked
k     = discretize(wtp, cuts);
INPUT = struct();
INPUT.bounds   = [cuts(k)', cuts(k+1)'];        % intervals [l, u): l is paid, u is not; l == u is an exact value
INPUT.SimStats = 1;                             % mean, median and quantiles of the fitted distribution
Results = DistFit(INPUT, 11);                   % 11 = lognormal (codes: README, "Distributions")
Results.OutputFile = xlsResults('DistFit_lognormal.xlsx', Results.R_out);   % saves the table, prints where
```

`Results.beta`, `Results.std`, `Results.pv`, `Results.stars` are the estimates, standard errors, p-values and
stars; `Results.fval` the log-likelihood; `Results.AIC`, `Results.BIC` the criteria divided by n; `Results.flag`
the exit flag of the optimizer; `Results.stats` the simulated statistics; `Results.R_out` the table as a cell
array. `demo.m` fits 22 distributions to the survey data in `data.mat` (a few minutes), prints a table comparing them
(LL, AIC, BIC) and saves the results table of each.

## Where the output goes

- `DistFit` prints the iterations and the results table to the command window and returns `Results`. It writes
  no file. To keep the screen output, capture it (`txt = evalc('Results = DistFit(INPUT, 11);')`) or switch
  on `diary`.
- `xlsResults(name, Results.R_out)` writes the table to `name` (.xls or .xlsx; a name without a folder is
  relative to the current folder), returns the full path and prints as its last line
  `Results saved to: <full path>`. It returns `''` with a warning if the file cannot be written (folder
  missing, file open in Excel). Store the path in `Results.OutputFile`, as `demo.m` does.

After you estimate a model for the user, always tell the user where the results are: give a link to the
results file (the path on the line `Results saved to:` at the end of the output, also in `Results.OutputFile`)
and, when the user may want the full screen output, to the log (`Screen output saved to:`,
`Results.OutputLog`; DistFit keeps no log of its own - the line appears when a `diary` is on and
`printOutputLinks` is on the path). Quote estimates from that file or from the returned struct, with standard
errors and significance stars (*** p<0.01, ** p<0.05, * p<0.10).

## Conventions of the author - keep them

- Standard errors come from the inverse of the observed Hessian (`INPUT.HessEstFix = 3`, the default). Do not
  switch to BHHH (1, 2) or to robust (sandwich) standard errors unless the user asks. `Results.HessEstFix` says
  which matrix was used: if it is not 3, the Hessian was not positive definite and the output has a warning -
  report that. Standard errors of Inf or NaN mean that the model is not identified or an estimate is at the limit of its range.
- Significance stars: `***` p < 0.01, `**` p < 0.05, `*` p < 0.10 (two-sided z test of the parameter against 0).
  Report estimates that are not significant too.
- Do not change defaults, option names, the layout of `R_out` or file names: scripts and stored results of
  users depend on them.

## Things that go wrong silently if you do not check

- Check `Results.flag > 0` and read the `WARNING:` lines of the output (weights rescaled, observations skipped
  because of missing covariates, zeros not included in any observation, Hessian not positive definite).
- Zeros: with `INPUT.Spike = 1` or `INPUT.Censor0 = 1` an exact zero is `[0 0]`, and an interval `[0 u]` includes
  zero. If zeros are known separately, a positive answer in the lowest class is `[realmin u]` (README, "Coding
  the responses").
- `INPUT.ExpB = 1` for a parameter means that the model uses `exp(b)`: `Results.beta` and its standard error
  are then on the log scale (`log(sigma)` in the results table), and starting values in `b0` must be logs too.
- `INPUT.SimStats = 1` uses the global random number stream: set `rng` before the call for reproducible
  numbers (`INPUT.SimDraws`, default 10000, is the number of parameter draws). A mean of Inf is a result: the fitted
  distribution has no finite mean (log-logistic with sigma >= 1); report the median. An s.e. or upper limit of Inf means that
  the mean is infinite in a part of the parameter draws (README, "Results").
- Standard errors and limits of the mean, median and quantiles of WTP from `SimStats` of a version before 25 December 2026 are
  too large, for the mean by a factor of about sqrt(1 + n/1000) (README, "Results estimated with earlier versions").
- Log-likelihoods are comparable between distributions only for the same data and the same treatment of
  zeros; a model with exact values has densities in its likelihood, so its LL changes with the units of WTP.
- A very large standard error (a spike index near -8, nu, s or a Johnson parameter running away) means the
  model sits at a limit of the distribution or the parameter is not identified (README, "Known limitations"):
  say so, do not report such numbers as estimates, and do not use `SimStats` of that model.
- A field of `INPUT` that DistFit does not know is ignored without a message: weights are `INPUT.WT` (not `W`), and a
  misspelt option has no effect. Compare the names with the table in README, "Options".
- Standard errors stored with a version from February 2017 to 21 December 2026 can be several times too small, and some
  estimates of these versions are not at the maximum (README, "Results estimated with earlier versions"): run the test given
  there, or estimate the model again, before you quote such results.
- `INPUT.Algorithm = 'trust-region-reflective'` cannot be used (fmincon refuses it for this problem).
- DistFit leaves the last iterate of the optimizer in the global `B_backup` (through `outputf` of Tools). Run
  `clear global B_backup` before you estimate a DCE or CDM model in the same session, or it may start from these values.

## Tests

```matlab
addpath('C:\path\to\DistFit\tests');
[T, allpass] = run_tests('C:\path\to\Tools');   % about 2 minutes; add a copy of another version as the 2nd argument for the regression test
```

In batch mode: `matlab -batch "addpath('tests'); [~,ok] = run_tests('C:\path\to\Tools'); exit(double(~ok))"` from the
DistFit folder (exit code 1 if a check fails). Add a check to `tests/` for every change of behaviour;
the likelihood is `LL_DistFit.m`, and `tests/test_ll_by_hand.m` shows how to test a contribution against a
formula written out by hand.

## Editing the code

Text files are ASCII or UTF-8; the repository stores LF line ends (with `core.autocrlf` on Windows the working
tree has CRLF). Do not reformat or re-encode files. One logical change per commit, with what was wrong, who is
affected and how it was checked.

function T = test_regression(masterdir)
% Regression test against another copy of DistFit (e.g. git archive of origin/master in masterdir).
% Models whose likelihood does not change (continuous distributions without an intended change, no mass at 0,
% interval data) must give the same estimates, LL and standard errors up to floating-point differences (the
% removed -eps in the CDF arguments changes the last digits). Intended changes are listed, not failed.

T = tnew();
if nargin < 1 || isempty(masterdir) || ~exist(fullfile(masterdir, 'DistFit.m'), 'file')
    T = tcheck(T, 'Regression vs master: skipped (no master copy given)', true);
    return
end
branchdir = fileparts(fileparts(mfilename('fullpath')));
intended = [5 18 21 22 23 31 32]; % uniform, inverse Gaussian, Johnson SB/SL, truncated normal: audit fixes; Poisson, NB: interval semantics
dists = [0:6, 10:23, 31, 32];

% synthetic payment-card data, positive WTP (lognormal), no zeros
rng(401, 'twister');
w = lognrnd(3, 0.9, 1500, 1);
cuts = [0 2 5 10 20 35 50 75 100 150 250 500];
B = payment_card(w, cuts);
Bint = [floor(w), floor(w) + 3]; % integer intervals for the discrete distributions

for d = dists
    if any(d == [31 32])
        INPUT = struct('bounds', Bint);
    else
        INPUT = struct('bounds', B);
    end
    [Rm, em] = runver(masterdir, INPUT, d);
    [Rb, eb] = runver(branchdir, INPUT, d);
    if ~isempty(em) || ~isempty(eb)
        detail = sprintf('master: %s | branch: %s', msgor(em, Rm), msgor(eb, Rb));
        T = tcheck(T, sprintf('Regression dist %d: %s', d, ifelse(isempty(eb), 'error in master only (fixed)', 'error in the branch')), isempty(eb), detail);
        continue
    end
    dLL = Rb.fval - Rm.fval;
    db = maxreldiff(Rb.beta, Rm.beta);
    ds = maxreldiff(Rb.std, Rm.std);
    % the likelihood functions themselves, both evaluated at the master's estimates
    [LLm, vm] = llat(masterdir, INPUT.bounds, d, Rm.beta, false);
    [LLb, vb] = llat(branchdir, INPUT.bounds, d, Rm.beta, true);
    same = abs(LLb - LLm) < 1e-8*max(1, abs(LLm));
    % contributions may differ for probabilities below 1e-7 in the upper tail: the branch takes them from upper-tail
    % probabilities (and the pmf of a count), where F(u) - F(l) has few or no digits left. The estimates are then
    % compared under the branch's likelihood.
    chg = abs(vb - vm) > 1e-9*max(1, abs(vm));
    tailonly = ~same && all(vb(chg) < log(1e-7) & vm(chg) < log(1e-7));
    LLbb = llat(branchdir, INPUT.bounds, d, Rb.beta, true); % the branch's likelihood at the branch's estimates
    detail = sprintf('LL at master estimates: master %.6f, branch %.6f; estimated LL master %.6f, branch %.6f (diff %.2g); max rel. diff. beta %.2g, s.e. %.2g; exit flags %d/%d', ...
        LLm, LLb, Rm.fval, Rb.fval, dLL, db, ds, Rm.flag, Rb.flag);
    if tailonly
        detail = sprintf('%s; %d contributions differ, all probabilities below 1e-7 in the upper tail (exact in the branch); branch likelihood at the branch estimates %.6f', detail, sum(chg), LLbb);
    end
    if any(d == intended)
        T = tcheck(T, sprintf('Regression dist %d: intended change (listed, not tested)', d), true, detail);
    else
        estok = (abs(dLL) < 1e-6*max(1, abs(Rm.fval)) && db < 1e-4 && ds < 1e-3) || dLL > -1e-6 || (tailonly && LLbb > LLb - 1e-6);
        if d == 6 && same && ~estok % known issue: Johnson SU optimisation stops on a ridge, the end point depends on the path
            T = tcheck(T, sprintf('Regression dist %d: same likelihood; optimizer end point differs (known Johnson SU convergence issue, see README)', d), true, detail);
        else
            T = tcheck(T, sprintf('Regression dist %d: same likelihood%s; estimates the same or branch LL not lower', d, ifelse(tailonly, ' except probabilities below 1e-7 in the upper tail', '')), (same || tailonly) && estok, detail);
        end
    end
end

% Spike = 1, lognormal, zeros answered "0" on the card ([0 2)): the rule l <= 0 < u is the master's - same model
rng(402, 'twister');
w = lognrnd(3, 0.9, 1500, 1); w(rand(1500,1) < 0.25) = 0;
INPUT = struct('bounds', payment_card(w, cuts), 'Spike', 1);
[Rm, ~] = runver(masterdir, INPUT, 11);
[Rb, ~] = runver(branchdir, INPUT, 11);
LLm = llat(masterdir, INPUT.bounds, 11, Rm.beta, false, true);
LLb = llat(branchdir, INPUT.bounds, 11, Rm.beta, true, true);
T = tcheck(T, 'Regression lognormal + spike, zeros in [0 2) (old scripts): same likelihood and estimates', ...
    abs(LLb - LLm) < 1e-8*abs(LLm) && maxreldiff(Rb.beta, Rm.beta) < 1e-4, ...
    sprintf('LL at master estimates %.6f / %.6f; estimated LL master %.6f, branch %.6f; spike prob. %.4f vs %.4f', LLm, LLb, Rm.fval, Rb.fval, normcdf(Rm.beta(3)), normcdf(Rb.beta(3))));
end


function [R, msg] = runver(dir, INPUT, dist)
R = []; msg = '';
p = path; d0 = cd(dir); % the current folder comes before the path
addpath(dir, '-begin'); rehash; clear DistFit LL_DistFit
try
    assert(strcmp(fileparts(which('DistFit')), dir), 'wrong DistFit on path');
    rng(1, 'twister');
    [~, R] = evalc('DistFit(INPUT, dist)');
catch err
    msg = err.message;
end
cd(d0); path(p); rehash; clear DistFit LL_DistFit
end

function [v, c] = llat(dir, bounds, dist, b, newsig, spike)
% sum v of the log-likelihood contributions c of the given version at parameters b (no covariates, weights 1)
if nargin < 6
    spike = false;
end
p = path; d0 = cd(dir);
addpath(dir, '-begin'); rehash; clear LL_DistFit
n = size(bounds, 1);
if newsig
    c = LL_DistFit(bounds, zeros(n,0), ones(n,1), dist, spike, 1, false(numel(b),1), b, false);
else
    c = LL_DistFit(bounds, zeros(n,0), ones(n,1), dist, spike, 1, false(numel(b),1), b);
end
v = sum(c);
cd(d0); path(p); rehash; clear LL_DistFit
end

function r = maxreldiff(a, b)
% maximum relative difference, positions where both are NaN ignored
k = ~(isnan(a) & isnan(b));
r = max([0; abs(a(k) - b(k)) ./ max(abs(b(k)), 1e-8)]);
end

function s = msgor(m, R)
if isempty(m)
    s = sprintf('LL %.6f', R.fval);
else
    s = ['error: ', m];
end
end

function s = ifelse(c, a, b)
if c, s = a; else, s = b; end
end

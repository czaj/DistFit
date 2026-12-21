function T = test_audit_fixes()
% One check for each correction made after the audit of DistFit (see README, "Changes").

T = tnew();
cuts = [0 2 5 10 20 35 50 75 100 150 250 500];

% (a) starting value of the spike = share of zeros (zeros: upper bound 0, lower bound <= 0)
rng(301, 'twister');
w = lognrnd(3, 0.8, 1000, 1); w(rand(1000,1) < 0.35) = 0;
B = payment_card(w, cuts, 'exact');
R = dfit(struct('bounds', B, 'Spike', 1, 'MaxIter', 1), 11);
T = tcheck(T, '(a) spike starting value = norminv(share of zeros)', abs(R.b0(3) - norminv(mean(w == 0))) < 1e-12, sprintf('b0 = %.4f, norminv(share) = %.4f', R.b0(3), norminv(mean(w == 0))));

% (c) no density in place of a zero interval probability: an interval far in the tail gets the floor eps
v = LL_DistFit([9 10], zeros(1,0), 1, 0, false, 1, false(2,1), [0 1], false);
T = tcheck(T, '(c) interval with probability 0 in floating point: log(eps), not log of a density', abs(v - log(eps)) < 1e-12);

% (d) SimStats with a spike: the uncertainty of p reaches P(W = 0)
rng(302, 'twister');
w = lognrnd(3, 0.8, 300, 1); w(rand(300,1) < 0.3) = 0;
R = dfit(struct('bounds', payment_card(w, cuts, 'exact'), 'Spike', 1, 'SimStats', 1), 11);
seP0 = R.stats(2, end); seSpike = R.stats(2, 13);
T = tcheck(T, '(d) SimStats: s.e. of P(W = 0) reflects the s.e. of the spike probability', seP0 > 0.8*seSpike && seP0 < 1.5*seSpike, sprintf('s.e. P(W=0) %.4f, s.e. p.spike %.4f', seP0, seSpike));

% (e) fminsearch keeps the observed Hessian (HessEstFix = 3)
rng(303, 'twister');
w = normrnd(20, 8, 2000, 1);
B = payment_card(max(w, 0), cuts); B(w <= 0, :) = repmat([-Inf 0], sum(w <= 0), 1);
R1 = dfit(struct('bounds', B), 0);
R2 = dfit(struct('bounds', B, 'Algorithm', 'search'), 0);
rel = max(abs(R2.std - R1.std) ./ R1.std);
T = tcheck(T, '(e) Algorithm = search with HessEstFix = 3 uses the observed Hessian', R2.HessEstFix == 3 && rel < 1e-3, sprintf('max rel. diff. of s.e. vs fmincon %.2g', rel));

% (f) ExpB: constraint on exp(b), so sigma < 1 is reachable
rng(304, 'twister');
w = normrnd(2, 0.5, 3000, 1);
B = [floor(w*4)/4, floor(w*4)/4 + 0.25];
R = dfit(struct('bounds', B, 'ExpB', [0 1]), 0);
T = tcheck(T, '(f) ExpB on sigma: exp(b) estimated below 1 (true 0.5)', abs(exp(R.beta(2)) - 0.5) < 3*exp(R.beta(2))*R.std(2) && R.flag > 0, sprintf('exp(b2) = %.4f', exp(R.beta(2))));
x = randn(3000,1);
w = normrnd(2, 0.5 + 0.1*x.^2, 3000, 1);
B = [floor(w*4)/4, floor(w*4)/4 + 0.25];
R = dfit(struct('bounds', B, 'X', x.^2, 'ExpB', [0 1 0 0]), 0);
ok = R.flag > 0 && all(exp(R.beta(2)) + x.^2*R.beta(4) > 0);
T = tcheck(T, '(f) ExpB on sigma with a covariate: nonlinear constraint exp(b) + X*b_cov > 0 holds', ok, sprintf('exp(b2) = %.4f, b_cov = %.4f (true 0.5, 0.1)', exp(R.beta(2)), R.beta(4)));

% (g) uniform: support contains all intervals; a left-open interval (-Inf, u] is allowed
rng(305, 'twister');
w = 2 + 6*rand(2000, 1);
B = [floor(w), floor(w) + 1]; B(1,:) = [-Inf 3];
R = dfit(struct('bounds', B), 5);
T = tcheck(T, '(g) uniform: min <= lower bounds, max >= upper bounds, (-Inf, 3] accepted', R.flag > 0 && R.beta(1) <= min(B(2:end,1)) + 1e-6 && R.beta(2) >= max(B(:,2)) - 1e-6, sprintf('min %.4f, max %.4f', R.beta(1), R.beta(2)));

% (g) Johnson SB: support (xi, xi + lambda) contains all intervals
rng(306, 'twister');
w = JohnsonRND('SB', 0.3, 1.2, 1, 10, [3000 1]);
B = [floor(w), floor(w) + 1];
R = dfit(struct('bounds', B), 21);
T = tcheck(T, '(g) Johnson SB: xi <= min lower bound, xi + lambda >= max upper bound', R.flag > 0 && R.beta(3) <= min(B(:,1)) + 1e-6 && R.beta(3) + R.beta(4) >= max(B(:,2)) - 1e-6, sprintf('xi %.4f, xi+lambda %.4f, bounds %g-%g', R.beta(3), R.beta(3)+R.beta(4), min(B(:,1)), max(B(:,2))));

% (g) Johnson SL: lambda fixed at 1 by default, the remaining parameters identified (observed Hessian used)
rng(307, 'twister');
w = JohnsonRND('SL', -1, 1.5, 0, 1, [3000 1]);
B = [floor(w*2)/2, floor(w*2)/2 + 0.5];
R = dfit(struct('bounds', B), 22);
T = tcheck(T, '(g) Johnson SL: lambda fixed (BActive), observed Hessian positive definite', R.flag > 0 && ~R.BActive(4) && R.HessEstFix == 3 && all(~isnan(R.std(1:3))), sprintf('beta %s, s.e. %s', mat2str(R.beta', 4), mat2str(R.std', 3)));

% (g) truncated normal: recovery and SimStats mean
rng(308, 'twister');
w = 2 + 3*trandn(-2/3*ones(5000,1), Inf(5000,1));
R = dfit(struct('bounds', [w w], 'SimStats', 1), 23);
z = (R.beta' - [2 3]) ./ R.std';
a = -R.beta(1)/R.beta(2); m = R.beta(1) + R.beta(2)*normpdf(a)/(1 - normcdf(a));
T = tcheck(T, '(g) truncated normal: parameters recovered, SimStats mean = analytic truncated mean', all(abs(z) < 3) && abs(R.stats(1,1) - m) < 0.05, sprintf('z %s, SimStats mean %.4f, analytic %.4f', mat2str(z, 3), R.stats(1,1), m));

% input checks
INPUT = struct('bounds', B);
try
    DistFit(INPUT, 0, [], 1); ok = false;
catch
    ok = true;
end
T = tcheck(T, 'Input: more than 3 arguments is an error', ok);
R = dfit(struct('bounds', [w w], 'X', []), 0);
T = tcheck(T, 'Input: empty X means no covariates', numel(R.beta) == 2);
ok = 0;
msgs = {};
cases = {struct('bounds', [0 0; 1 2], 'Spike', 2, 'Censor0', 0), 0; struct('bounds', [0 0; 1 2], 'Censor0', 1), 11; ...
    struct('bounds', [-2 -1; 1 2], 'Censor0', 1), 0; struct('bounds', [-Inf 0; 1 2], 'Censor0', 1), 0; struct('bounds', [0 0; 1 2], 'Spike', 3), 0};
for i = 1:size(cases,1)
    try
        dfit(cases{i,1}, cases{i,2});
    catch err
        ok = ok + 1; msgs{end+1} = err.message; %#ok<AGROW>
    end
end
T = tcheck(T, 'Input: errors for Spike = 2 with Censor0 = 0, Censor0 with lognormal, Censor0 with [-2 -1) and [-Inf 0), Spike = 3', ok == 5, strjoin(msgs, ' | '));

% warning when the model has a mass at 0 but no observation includes 0
txt1 = evalc('DistFit(struct(''bounds'', [1 2; 2 4; 4 Inf; 3 5], ''Spike'', 1, ''MaxIter'', 5), 11)');
txt2 = evalc('DistFit(struct(''bounds'', [0 2; 2 4; 4 Inf; 3 5], ''Spike'', 1, ''MaxIter'', 5), 11)');
txt3 = evalc('DistFit(struct(''bounds'', [0 0; 2 4; 4 Inf; 3 5], ''Censor0'', 1, ''MaxIter'', 5), 1)');
k = 'no observation includes WTP = 0';
T = tcheck(T, 'Warning when Spike/Censor0 is on and no observation includes 0 (not for [0 2) or [0 0])', ...
    contains(txt1, k) && ~contains(txt2, k) && ~contains(txt3, k));
end

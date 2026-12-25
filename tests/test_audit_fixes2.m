function T = test_audit_fixes2()
% One check (or a few) for each correction of the audit of December 2026 (see README, "Changes of December 2026").
% Simulated data (one check uses the data of demo.m); the letters refer to the sections below.

T = tnew();
cuts = [0 2 5 10 20 35 50 75 100 150 250 500];

% (a) covariance matrix: the observed Hessian has its off-diagonal elements (negative binomial, R and P correlated);
%     standard errors equal those from a plain central-difference Hessian; BHHH from jacobianest = BHHH from numdiff
rng(501, 'twister');
n = 800;
y = nbinrnd(3, 0.4, n, 1);
R = dfit(struct('bounds', [y y]), 32);
nll = @(b) -sum(LL_DistFit([y y], zeros(n,0), ones(n,1), 32, false, 1, false(2,1), b, false));
se = sqrt(diag(inv(numhess(nll, R.beta))));
rel = max(abs(R.std - se) ./ se);
T = tcheck(T, '(a) observed Hessian: s.e. equal those from central differences (negative binomial, correlated parameters)', ...
    rel < 1e-3 && abs(R.hess(1,2)) > 0.1*sqrt(R.hess(1,1)*R.hess(2,2)), sprintf('max rel. diff. of s.e. %.2g, hess(1,2) = %.4g', rel, R.hess(1,2)));
%     closed forms: a normal regression on a covariate that is not centred (constant and slope correlated), and the
%     gamma distribution with a large shape parameter (a and b correlated)
rng(508, 'twister');
Z = [ones(n,1), 1.8 + 6.2*rand(n,1)]; % a constant and age in decades
w = Z*[20; 2] + 10*randn(n,1);
Rn = dfit(struct('bounds', [w w], 'X', Z(:,2), 'BActive', [1 1 1 0]), 0);
s = sqrt(mean((w - Z*(Z\w)).^2)); V = inv(Z'*Z);
se = s*[sqrt(V(1,1)); 1/sqrt(2*n); sqrt(V(2,2))];
rel = max(abs(Rn.std(1:3) - se) ./ se);
T = tcheck(T, '(a) normal with a covariate that is not centred, exact values: s.e. of the constant, sigma and the slope as in a linear regression', ...
    rel < 1e-4, sprintf('s.e. %s, regression %s', mat2str(Rn.std(1:3)', 4), mat2str(se', 4)));
rng(509, 'twister');
w = gamrnd(12, 2.5, n, 1);
Rg = dfit(struct('bounds', [w w]), 15);
a = Rg.beta(1); b = Rg.beta(2);
se = sqrt(diag(inv(n*[psi(1,a), 1/b; 1/b, a/b^2])));
rel = max(abs(Rg.std - se) ./ se);
T = tcheck(T, '(a) gamma with shape 12, exact values: s.e. from the closed form of the information matrix', ...
    rel < 1e-4, sprintf('s.e. %s, closed form %s', mat2str(Rg.std', 4), mat2str(se', 4)));
R1 = dfit(struct('bounds', [y y], 'HessEstFix', 1), 32, R.beta);
R2 = dfit(struct('bounds', [y y], 'HessEstFix', 2), 32, R.beta);
rel = max(abs(R2.std - R1.std) ./ R1.std);
T = tcheck(T, '(a) BHHH: HessEstFix = 2 (jacobianest) gives the s.e. of HessEstFix = 1 (finite differences)', ...
    R1.HessEstFix == 1 && R2.HessEstFix == 2 && rel < 1e-3, sprintf('max rel. diff. %.2g; s.e. %s', rel, mat2str(R2.std', 4)));
rng(510, 'twister');
w = max(evrnd(32.7, 4.7, n, 1), 0); w(rand(n,1) < 0.25) = 0;
Bz = payment_card(w, [0 22 27 29.5 31.5 33.5 35 37]); % the zeros are in the lowest class [0 22), with 10% of the positive WTP
R1 = dfit(struct('bounds', Bz, 'Spike', 1, 'HessEstFix', 1), 2);
R2 = dfit(struct('bounds', Bz, 'Spike', 1, 'HessEstFix', 2), 2, R1.beta);
rel = max(abs(R2.std - R1.std) ./ R1.std);
T = tcheck(T, '(a) BHHH with a spike and zeros in the class [0 22): HessEstFix = 2 gives the s.e. of HessEstFix = 1', ...
    R1.HessEstFix == 1 && R2.HessEstFix == 2 && rel < 1e-3, sprintf('max rel. diff. %.2g; s.e. %s', rel, mat2str(R2.std', 4)));

% (b) interval probabilities in the upper tail: from the upper-tail probabilities, not F(u) - F(l)
LL = @(bounds, dist, b) LL_DistFit(bounds, zeros(size(bounds,1),0), ones(size(bounds,1),1), dist, false, 0, false(numel(b),1), b, false);
S = @(z) 0.5*erfc(z/sqrt(2));
v = LL([7 7.5; 9 9.5; 9 Inf], 0, [0 1]);
p = [S(7) - S(7.5); S(9) - S(9.5); S(9)];
T = tcheck(T, '(b) normal, intervals 7 to 9.5 s.d. above the mean: log of the upper-tail difference', max(abs(v - log(p))) < 1e-10, sprintf('%s vs %s', mat2str(v', 8), mat2str(log(p)', 8)));
v = LL([40 40; 30 45], 31, 3);
p = [poisspdf(40, 3); poisscdf(29, 3, 'upper') - poisscdf(44, 3, 'upper')];
T = tcheck(T, '(b) Poisson, a count and a class far in the upper tail: pmf and upper-tail difference', max(abs(v - log(p))) < 1e-10, sprintf('%s vs %s', mat2str(v', 8), mat2str(log(p)', 8)));
v = LL([30 31; 50 60], 23, [1 2]);
a = -1/2; p = [S((30-1)/2) - S((31-1)/2); S((50-1)/2) - S((60-1)/2)] / S(a);
T = tcheck(T, '(b) truncated normal, intervals far in the upper tail', max(abs(v - log(p))) < 1e-9, sprintf('%s vs %s', mat2str(v', 8), mat2str(log(p)', 8)));

% (c) optimizer: each constraint once - distributions with a flat direction stay at the maximum
rng(502, 'twister');
n = 2000;
y = 20 + 8*trnd(5, n, 1);
R = dfit(struct('bounds', [y y]), 4);
ll = @(b) sum(LL_DistFit([y y], zeros(n,0), ones(n,1), 4, false, 1, false(3,1), b, false));
pd = fitdist(y, 'tLocationScale');
rel = max(abs(R.beta' - pd.ParameterValues) ./ abs(pd.ParameterValues));
T = tcheck(T, '(c) t location-scale, exact data: LL not below the starting values, same estimates as fitdist', ...
    R.flag > 0 && R.fval >= ll(R.b0) - 1e-6 && rel < 1e-3, sprintf('nu = %.4g, LL %.4f (start %.4f), max rel. diff. to fitdist %.2g', R.beta(3), R.fval, ll(R.b0), rel));
x = 2*rand(n,1) - 1;
R = dfit(struct('bounds', [y y], 'X', x), 4);
llx = @(b) sum(LL_DistFit([y y], x, ones(n,1), 4, false, 1, false(6,1), b, false));
T = tcheck(T, '(c) t location-scale with a covariate (constraints differ between observations): LL not below the starting values', ...
    R.flag > 0 && R.fval >= llx(R.b0) - 1e-6 && R.beta(3) < 100, sprintf('nu = %.4g, LL %.4f (start %.4f)', R.beta(3), R.fval, llx(R.b0)));
rng(503, 'twister');
w = JohnsonRND('SU', -0.8, 1.5, 10, 12, [n 1]);
B = [floor(w), floor(w) + 1];
R = dfit(struct('bounds', B), 6);
llt = sum(LL_DistFit(B, zeros(n,0), ones(n,1), 6, false, 1, false(4,1), [-0.8 1.5 10 12], false));
z = (R.beta' - [-0.8 1.5 10 12]) ./ R.std';
T = tcheck(T, '(c) Johnson SU, interval data: LL not below the LL at the true parameters, estimates within 4 s.e.', ...
    R.flag > 0 && R.fval >= llt - 1e-6 && all(abs(z) < 4), sprintf('beta %s, LL %.4f (true parameters %.4f)', mat2str(R.beta', 4), R.fval, llt));
rng(504, 'twister');
w = 15 + 20*trandn(-15/20*ones(n,1), Inf(n,1));
R = dfit(struct('bounds', payment_card(w, cuts)), 23);
z = (R.beta' - [15 20]) ./ R.std';
T = tcheck(T, '(c) truncated normal, payment card: parameters recovered', R.flag > 0 && all(abs(z) < 4) && R.HessEstFix == 3, sprintf('beta %s, z %s', mat2str(R.beta', 4), mat2str(z, 3)));
% a thin-tailed distribution fitted to heavy-tailed data (needs (b) too): the same maximum with two algorithms
rng(401, 'twister');
w = lognrnd(3, 0.9, 1500, 1);
Ri = dfit(struct('bounds', payment_card(w, cuts)), 0);
Rs = dfit(struct('bounds', payment_card(w, cuts), 'Algorithm', 'sqp'), 0);
T = tcheck(T, '(c) normal fitted to lognormal payment-card data: interior-point and sqp reach the same LL, observed Hessian used', ...
    abs(Ri.fval - Rs.fval) < 1e-4 && Ri.HessEstFix == 3 && Rs.HessEstFix == 3, sprintf('LL %.6f and %.6f, HessEstFix %d and %d', Ri.fval, Rs.fval, Ri.HessEstFix, Rs.HessEstFix));

% kinds of data for which the optimizer stopped below the LL at the true parameters, or did not start, with the automatic
% starting values
n = 600;
bid = [15; 22; 28; 35; 45];
cases = { ... % seed, name, distribution, name for random(), true parameters, kind of data
    524, 't location-scale, payment card with an open top class',          4, 'tLocationScale',          [30 8 3],   'card'; ...
    525, 'uniform, exact values above 0',                                  5, 'Uniform',                 [5 60],     'exact'; ...
    526, 'negative binomial, classes with underdispersed midpoints',      32, 'NegativeBinomial',        [5 0.6],    'classes'; ...
    521, 'lognormal, single-bounded dichotomous choice',                  11, 'Lognormal',               [3.3 0.4],  'bid'; ...
    522, 'Birnbaum-Saunders, single-bounded dichotomous choice',          16, 'BirnbaumSaunders',        [30 0.2],   'bid'; ...
    523, 'generalized extreme value, single-bounded dichotomous choice',   3, 'GeneralizedExtremeValue', [0.1 8 25], 'bid'; ...
    527, 'normal + spike, zeros in the lowest class [0 u)',                0, 'Normal',                  [30 5],     'zeros'; ...
    };
for i = 1:size(cases, 1)
    [seed, label, dist, name, btrue, kind] = cases{i,:};
    rng(seed, 'twister');
    th = num2cell(btrue);
    w = random(name, th{:}, n, 1);
    spike = false;
    switch kind
        case 'bid'
            b = bid(randi(5, n, 1)); B = [zeros(n,1), b];
            B(w >= b, :) = [b(w >= b), Inf(sum(w >= b), 1)];
        case 'card'
            B = payment_card(max(w, 0), [0 10 18 24 28 32 36 42 50]);
        case 'classes'
            B = payment_card(w, [0 3 6]);
        case 'exact'
            B = [w w];
        case 'zeros'
            w(rand(n,1) < 0.25) = 0; B = payment_card(w, [0 24 27 30 33 36 40]);
            btrue = [btrue norminv(0.25)]; spike = true; %#ok<AGROW>
    end
    if dist == 5, btrue = [min(w) max(w)]; end % the maximum likelihood estimates of the uniform
    llt = sum(LL_DistFit(B, zeros(n,0), ones(n,1), dist, spike, 1, false(numel(btrue),1), btrue, false));
    try
        R = dfit(struct('bounds', B, 'Spike', spike), dist);
        ok = R.flag > 0 && R.fval >= llt - 0.01;
        msg = sprintf('LL %.4f, at the true parameters %.4f; beta %s, true %s', R.fval, llt, mat2str(R.beta', 4), mat2str(btrue, 4));
    catch err
        ok = false; msg = err.message;
    end
    T = tcheck(T, ['(c) ' label ': LL not below the LL at the true parameters'], ok, msg);
end

% distributions with thin tails fitted to skewed data: observations at the limit of RealMin = 1 (eps) have no gradient, and the
% likelihood has several local maxima; compared with the maximum on a grid
L = load(fullfile(fileparts(which('DistFit')), 'data.mat'));
B = [L.WTPfpL L.WTPfpU]; B(B(:,2) == 401, 2) = Inf; % the data of demo.m
R = dfit(struct('bounds', B, 'Spike', 1), 14);
[best, at] = gridmax(B, 14, true, 35:0.5:65, -0.42:0.01:-0.36);
T = tcheck(T, '(c) Rayleigh + spike, data of demo.m: LL not below the maximum on a grid', R.fval >= best, ...
    sprintf('LL %.4f, grid %.4f; beta %s, grid %s', R.fval, best, mat2str(R.beta', 4), mat2str(at, 4)));
rng(7001, 'twister');
B = payment_card(lognrnd(3, 1, 500, 1), [0 1 5 10 20 30 50 75 100 150 200 300 400]);
R = dfit(struct('bounds', B), 2);
[best, at] = gridmax(B, 2, false, 50:0.5:70, 50:0.5:80);
T = tcheck(T, '(c) extreme value fitted to lognormal payment-card data: LL not below the maximum on a grid', R.fval >= best, ...
    sprintf('LL %.4f, grid %.4f; beta %s, grid %s', R.fval, best, mat2str(R.beta', 4), mat2str(at, 4)));

% (d) log-logistic: mu is the mean of log(WTP) and is negative when the median is below 1 (units of WTP)
rng(505, 'twister');
w = exp(random('Logistic', 3, 0.5, 1500, 1));
B = payment_card(w, cuts);
R1 = dfit(struct('bounds', B), 12);
R2 = dfit(struct('bounds', B/100), 12);
T = tcheck(T, '(d) log-logistic, WTP / 100: mu - log(100), sigma and LL unchanged', ...
    abs(R2.beta(1) - (R1.beta(1) - log(100))) < 1e-4 && abs(R2.beta(2) - R1.beta(2)) < 1e-4 && abs(R2.fval - R1.fval) < 1e-6*abs(R1.fval), ...
    sprintf('mu %.4f and %.4f, LL %.4f and %.4f', R1.beta(1), R2.beta(1), R1.fval, R2.fval));

% (e) ExpB: a row or a column, with or without b0; automatic starting values on the log scale
rng(506, 'twister');
w = normrnd(40, 30, 600, 1);
B = payment_card(max(w, 0), cuts); B(w <= 0, :) = repmat([-Inf 0], sum(w <= 0), 1);
R0 = dfit(struct('bounds', B), 0);
Ra = dfit(struct('bounds', B, 'ExpB', [0 1]), 0);
Rb = dfit(struct('bounds', B, 'ExpB', [0; 1]), 0);
Rc = dfit(struct('bounds', B, 'ExpB', [0 1]), 0, [40; log(30)]);
ok = all(abs([Ra.fval Rb.fval Rc.fval] - R0.fval) < 1e-6*abs(R0.fval)) && all(abs(exp([Ra.beta(2) Rb.beta(2) Rc.beta(2)]) - R0.beta(2)) < 1e-3*R0.beta(2));
T = tcheck(T, '(e) ExpB on sigma (about 30) as a row, as a column, and as a row with b0 as a column: the fit without ExpB', ok, ...
    sprintf('LL %.4f | %.4f %.4f %.4f; sigma %.4f | %.4f %.4f %.4f', R0.fval, Ra.fval, Rb.fval, Rc.fval, R0.beta(2), exp(Ra.beta(2)), exp(Rb.beta(2)), exp(Rc.beta(2))));

% (f) input handling: names as a string array, empty MaxIter, bounds of an integer class
x = randn(600, 1);
ok = true; msg = '';
try
    R = dfit(struct('bounds', B, 'X', [x x.^2], 'NamesX', ["age", "age2"]), 0);
    ok = strcmp(R.R_out{5,1}, 'age') && strcmp(R.R_out{6,1}, 'age2');
catch err
    ok = false; msg = err.message;
end
T = tcheck(T, '(f) INPUT.NamesX as a string array', ok, msg);
ok = true; msg = '';
try
    R = dfit(struct('bounds', B, 'MaxIter', []), 0);
    ok = abs(R.fval - R0.fval) < 1e-6*abs(R0.fval);
catch err
    ok = false; msg = err.message;
end
T = tcheck(T, '(f) INPUT.MaxIter = [] means the default', ok, msg);
rng(507, 'twister');
y = poissrnd(3, 400, 1);
ok = true; msg = '';
try
    Rint = dfit(struct('bounds', int32([y y])), 31);
    Rdbl = dfit(struct('bounds', [y y]), 31);
    ok = isequal(Rint.beta, Rdbl.beta);
catch err
    ok = false; msg = err.message;
end
T = tcheck(T, '(f) bounds of class int32 (counts): same result as double', ok, msg);

% (g) warning about observations not consistent with the distribution type
k = 'not consistent with the distribution type';
t1 = evalc('DistFit(struct(''bounds'', [-3 -1; -1 2; 2 4; 4 8; 1 5; 0 3], ''MaxIter'', 3), 21)');  % Johnson SB: support can be negative
t2 = evalc('DistFit(struct(''bounds'', [0 0; 1 1; 2 2; 0 0; 3 3; 1 4], ''MaxIter'', 3), 31)');        % Poisson: zero counts are valid
t3 = evalc('DistFit(struct(''bounds'', [-5 -1; 1 2; 2 4; 4 8; 1 5; 0.5 3], ''MaxIter'', 3), 11)');    % lognormal: [-5 -1) is impossible
t4 = evalc('DistFit(struct(''bounds'', [-3 -1; 1 1; 2 2; 0 0; 3 3; 1 4], ''MaxIter'', 3), 31)');      % Poisson: [-3 -1) is impossible
T = tcheck(T, '(g) no warning for Johnson SB with negative bounds or Poisson with zero counts; warning for impossible observations', ...
    ~contains(t1, k) && ~contains(t2, k) && contains(t3, k) && contains(t4, k));

% (h) xlsResults: written without Excel, full path returned and printed, an existing file is cleared
d = tempname; mkdir(d); old = cd(d);
try
    C = R0.R_out;
    [txt, p] = evalc('xlsResults(''DistFitNormal.xls'', C, 0)');
    lines = strsplit(strtrim(txt), newline);
    Rr = readcell(p);
    ok1 = strcmp(p, fullfile(pwd, 'DistFitNormal.xls')) && exist(p, 'file') == 2 && strcmp(strtrim(lines{end}), ['Results saved to: ' p]);
    ok2 = isequal(size(Rr), size(C)) && strcmp(Rr{2,2}, 'mu') && isequal(Rr{4,2}, C{4,2}) && isequal(Rr{end,2}, C{end,2});
    [~, p2] = evalc('xlsResults(''DistFitNormal.xls'', C(1:4,1:5), 0)');
    ok3 = isequal(size(readcell(p2)), [4 5]);
    lastwarn('');
    [~, p3] = evalc('xlsResults(fullfile(''no_such_folder'', ''x.xls''), C, 0)');
    [~, wid] = lastwarn;
    ok4 = isempty(p3) && strcmp(wid, 'DistFit:xlsResults:WriteFailed');
catch err
    ok1 = false; ok2 = false; ok3 = false; ok4 = false; txt = err.message;
end
cd(old);
try rmdir(d, 's'); catch, end %#ok<CTCH>
T = tcheck(T, '(h) xlsResults without Excel: full path returned and printed as "Results saved to:", table in place', ok1 && ok2, strrep(strtrim(txt), newline, ' | '));
T = tcheck(T, '(h) xlsResults: an existing file is cleared and rewritten; a folder that does not exist gives a warning and ''''', ok3 && ok4);

% (i) SimStats: parameter draws outside the parameter space (no WTP) are left out of P(W <= 0) and P(W = 0)
rng(601, 'twister');
w = raylrnd(20, 600, 1); w(rand(600,1) < 0.3) = 0;
rng(99, 'twister');
R = dfit(struct('bounds', [w w], 'Spike', 1, 'SimStats', 1), 20); % Rician fitted to Rayleigh data: s is near its bound 0 with a huge s.e., so about half of its draws are negative
T = tcheck(T, '(i) SimStats: P(W = 0) agrees with the spike probability when half of the parameter draws give no WTP (Rician, s not identified)', ...
    abs(R.stats(1,end) - R.stats(1,13)) < 0.02 && R.stats(2,end) < 0.05, sprintf('P(W = 0) %.4f (s.e. %.4f), p.spike %.4f (s.e. %.4f)', R.stats(1,end), R.stats(2,end), R.stats(1,13), R.stats(2,13)));

% (j) the warnings that DistFit switches off while it computes starting values are on again afterwards
ids = {'stats:gevfit:ConvergedToBoundary', 'stats:mlecov:NonPosDefHessian'};
s0 = warning; warning('on', ids{1}); warning('on', ids{2});
dfit(struct('bounds', B), 0);
s1 = warning('query', ids{1}); s2 = warning('query', ids{2});
warning(s0);
T = tcheck(T, '(j) the state of MATLAB''s warnings is the same after DistFit as before', strcmp(s1.state, 'on') && strcmp(s2.state, 'on'), sprintf('%s: %s, %s: %s', ids{1}, s1.state, ids{2}, s2.state));

% (k) units of WTP: the same maximum when the amounts are a million times larger or smaller
rng(511, 'twister');
B = payment_card(lognrnd(3, 0.6, 500, 1), cuts);
d = [0 6 15 19 20]; v = zeros(numel(d), 3);
for i = 1:numel(d)
    for j = 1:3
        R = dfit(struct('bounds', B*10^(6*(j-2))), d(i)); v(i,j) = R.fval;
    end
end
T = tcheck(T, '(k) LL does not depend on the units of WTP (normal, Johnson SU, gamma, Nakagami, Rician; amounts / 1e6, x 1, x 1e6)', ...
    all(max(v,[],2) - min(v,[],2) < 0.01), sprintf('LL %s', mat2str(v, 7)));
x = 1 + randi(6, 500, 1); % and of a covariate
R1 = dfit(struct('bounds', B, 'X', x), 3);
R2 = dfit(struct('bounds', B, 'X', x*1e4), 3);
T = tcheck(T, '(k) LL does not depend on the units of a covariate (generalized extreme value, x and 10 000 x)', abs(R1.fval - R2.fval) < 0.01, sprintf('LL %.4f and %.4f', R1.fval, R2.fval));

% (l) standard errors of a negative parameter that is large in absolute terms (truncated normal with mu < 0, amounts in thousands)
rng(512, 'twister');
w = -35 + 45*trandn(35/45*ones(1500,1), Inf(1500,1));
R1 = dfit(struct('bounds', [w w]), 23);
R2 = dfit(struct('bounds', [w w]*1e4), 23);
rel = max(abs(R2.std/1e4 ./ R1.std - 1));
T = tcheck(T, '(l) truncated normal with a negative mu: s.e. proportional to the units of WTP (x 1e4)', R1.beta(1) < 0 && R1.HessEstFix == 3 && rel < 1e-3, ...
    sprintf('beta %s, s.e. %s, s.e. of x 1e4 divided by 1e4: %s', mat2str(R1.beta', 4), mat2str(R1.std', 4), mat2str(R2.std'/1e4, 4)));

% (m) Spike = 1 with exact zeros [0 0]: they come from the spike only, so the support of the distribution need not contain 0. The
%     likelihood then has two separate parts: a share of zeros and the distribution of the other values
rng(513, 'twister');
n = 800; z = rand(n,1) < 0.25; bin = sum(z)*log(mean(z)) + sum(~z)*log(1 - mean(z));
w = {5, 20 + 60*rand(n,1), 'uniform on 20 to 80'; 21, 15 + 60./(1 + exp(-(randn(n,1) - 0.3)/1.2)), 'Johnson SB on 15 to 75'; 22, 15 + exp((randn(n,1) + 5)/1.8), 'Johnson SL from 15'};
for i = 1:3
    B = floor([w{i,2} w{i,2}]/5)*5 + [zeros(n,1) 5*ones(n,1)]; B(z,:) = 0;
    R = dfit(struct('bounds', B, 'Spike', 1), w{i,1});
    R0 = dfit(struct('bounds', B(~z,:)), w{i,1});
    T = tcheck(T, ['(m) spike with exact zeros, ' w{i,3} ': LL = LL of the positive values + LL of the share of zeros'], abs(R.fval - R0.fval - bin) < 0.01, ...
        sprintf('LL %.4f, separately %.4f; beta %s, positive values alone %s', R.fval, R0.fval + bin, mat2str(R.beta', 4), mat2str(R0.beta', 4)));
end

% (n) SimStats: mean of a distribution with a heavy right tail, and of a censored one
rng(514, 'twister');
w = exp(3 + 0.8*log(1./rand(1000,1) - 1));
R = dfit(struct('bounds', payment_card(w, cuts), 'SimStats', 1), 12);
m = exp(R.beta(1))*pi*R.beta(2)/sin(pi*R.beta(2));
T = tcheck(T, '(n) SimStats: mean of a log-logistic distribution with sigma = 0.8 as in the formula', abs(R.stats(1,1)/m - 1) < 0.05, sprintf('SimStats %.2f, formula at the estimates %.2f', R.stats(1,1), m));
w = max(5 + 20*trnd(3, 1000, 1), 0);
R = dfit(struct('bounds', [w w], 'Censor0', 1, 'SimStats', 1), 4);
m = integral(@(x) tcdf(-(x - R.beta(1))/R.beta(2), R.beta(3)), 0, Inf); % integral of P(WTP > x)
T = tcheck(T, '(n) SimStats: mean of max(WTP*,0), t location-scale with censoring at 0, equal to the integral of P(WTP > x)', abs(R.stats(1,1)/m - 1) < 0.02, sprintf('SimStats %.3f, integral at the estimates %.3f', R.stats(1,1), m));

% (o) SimStats: parameter draws of the truncated normal with sigma <= 0 are left out (here 3% of the draws)
rng(520, 'twister');
w = 5 + 25*trandn(-5/25*ones(40,1), Inf(40,1));
R = dfit(struct('bounds', floor([w w]/10)*10 + [zeros(40,1) 10*ones(40,1)], 'SimStats', 1), 23);
T = tcheck(T, '(o) SimStats of the truncated normal: no negative limit of the mean, P(W <= 0) = 0 in every parameter draw', ...
    normcdf(-R.beta(2)/R.std(2)) > 0.01 && R.stats(3,1) > 0 && all(R.stats(:,12) == 0), ...
    sprintf('beta %s, s.e. %s; mean %s, P(W <= 0) %s', mat2str(R.beta', 4), mat2str(R.std', 4), mat2str(R.stats(:,1)', 4), mat2str(R.stats(:,12)', 4)));

% (p) no covariance matrix (a covariate that does not vary): the method reported is the last one that was tried
rng(516, 'twister');
w = exprnd(25, 400, 1);
R = dfit(struct('bounds', [w w], 'X', zeros(400,1)), 11);
T = tcheck(T, '(p) model that is not identified: Results.HessEstFix = 1 (BHHH), not 0', R.HessEstFix == 1 && ~any(isfinite(R.std(3:4))), sprintf('HessEstFix %d, s.e. %s', R.HessEstFix, mat2str(R.std', 4)));

% (q) names of the parameters in the results table
R = dfit(struct('bounds', [w w]), 18);
Re = dfit(struct('bounds', [w w], 'ExpB', [0 1]), 0);
T = tcheck(T, '(q) results table: inverse Gaussian mu and lambda; log(sigma) for a parameter with ExpB = 1', isequal(R.R_out(2,[2 6]), {'mu','lambda'}) && isequal(Re.R_out(2,[2 6]), {'mu','log(sigma)'}), ...
    strjoin([R.R_out(2,[2 6]) Re.R_out(2,[2 6])], ', '));

% (r) Johnson SL with a covariate of lambda: the numerical derivatives also evaluate lambda < 0
x = rand(400, 1);
try
    R = dfit(struct('bounds', [w w] + 1, 'X', x, 'BActive', [1 1 1 0 0 0 0 1]), 22);
    ok = R.flag > 0 && isreal(R.std) && all(isfinite(R.std(1:3))) && isfinite(R.std(8)); msg = sprintf('beta %s, s.e. %s', mat2str(R.beta', 4), mat2str(R.std', 4));
catch err
    ok = false; msg = err.message;
end
T = tcheck(T, '(r) Johnson SL, lambda depends on a covariate: estimated', ok, msg);

% (s) generalized Pareto, exact values: the threshold is estimated at the smallest value, where the optimizer could not move, although k
%     and sigma were not at their maximum
rng(517, 'twister');
w = 1 + gprnd(0.2, 30, 0, 500, 1);
R = dfit(struct('bounds', [w w]), 17);
R0 = dfit(struct('bounds', [w w], 'BActive', [1 1 0]), 17, [0.1; 25; min(w)]);
T = tcheck(T, '(s) generalized Pareto, exact values: LL not below the LL with the threshold fixed at the smallest value', R.fval >= R0.fval - 0.01, ...
    sprintf('LL %.4f, threshold fixed %.4f; beta %s and %s', R.fval, R0.fval, mat2str(R.beta', 4), mat2str(R0.beta', 4)));

% (t) negative binomial: interval probabilities as from MATLAB's nbincdf (called with scalar parameters), and an evaluation of the
%     likelihood that does not take seconds when upper bounds are large (incomes in the thousands)
rng(518, 'twister');
l = [zeros(100,1); floor(3000*rand(1900,1))]; B = [l, l + 1 + floor(2000*rand(2000,1))]; B(1:50,2) = 1; B(51:60,2) = Inf; bNB = [0.6 0.002];
p = nbincdf(B(:,2) - 1, bNB(1), bNB(2)) - nbincdf(B(:,1) - 1, bNB(1), bNB(2)); up = nbincdf(B(:,1) - 1, bNB(1), bNB(2)) > 0.5;
p(up) = nbincdf(B(up,1) - 1, bNB(1), bNB(2), 'upper') - nbincdf(B(up,2) - 1, bNB(1), bNB(2), 'upper');
t0 = tic; f = LL_DistFit(B, zeros(2000,0), ones(2000,1), 32, false, 0, false(2,1), bNB, false); t0 = toc(t0);
T = tcheck(T, '(t) negative binomial with large bounds: probabilities as from nbincdf, evaluated in less than a second', max(abs(exp(f)./p - 1)) < 1e-9 && t0 < 1, ...
    sprintf('largest relative difference %.1e, time %.3f s', max(abs(exp(f)./p - 1)), t0));

% (u) SimStats: standard errors of the mean, the median and the 90% quantile of WTP as from the delta method, with and without a covariate
%     and a spike. When the statistics were computed from 1000 random values of WTP for each parameter draw, their noise made the standard
%     error of the mean sqrt(1 + n/1000) = 1.7 times too large in these data
rng(530, 'twister');
n = 2000; x = rand(n,1); z = rand(n,1) < 0.2; u = rand(n,1);
D = {11, 'lognormal', logninv(u, 2.5 + 0.6*x, 0.8), @(b) exp(b(1) + b(2)^2/2), @(b,q) exp(b(1) + b(2)*norminv(q));
    13, 'Weibull', wblinv(u, 20 + 15*x, 1.3), @(b) b(1)*gamma(1 + 1/b(2)), @(b,q) b(1)*(-log(1-q))^(1/b(2));
    3, 'generalized extreme value', gevinv(u, 0.15, 8, 30 + 10*x), @(b) b(3) + b(2)*(gamma(1-b(1)) - 1)/b(1), @(b,q) b(3) + b(2)*((-log(q))^(-b(1)) - 1)/b(1)};
for i = 1:3
    r = zeros(4,3); v = r; k = 2 + (D{i,1} == 3);
    for j = 1:4
        cov = any(j == [2 4]); sp = j > 2; w = D{i,3}; I = struct('SimStats', 1);
        if sp, w(z) = 0; I.Spike = 1; end
        if cov, I.X = x; end
        I.bounds = payment_card(w, cuts, 'exact');
        rng(531, 'twister'); R = dfit(I, D{i,1});
        bd = @(b) b(1:k) + cov*mean(x)*b(end-(k+sp)+(1:k)); % parameters of the distribution and the spike probability at the mean of x
        ps = @(b) sp*normcdf(b(k+sp) + cov*mean(x)*b(end));
        g = @(b) [(1-ps(b))*D{i,4}(bd(b)), D{i,5}(bd(b), (0.5-ps(b))/(1-ps(b))), D{i,5}(bd(b), (0.9-ps(b))/(1-ps(b)))];
        m = numel(R.beta); G = zeros(m,3);
        for a = 1:m, h = zeros(m,1); h(a) = 1e-3*R.std(a); G(a,:) = (g(R.beta+h) - g(R.beta-h))/(2*h(a)); end
        se = sqrt(diag(G'*R.ihess*G))';
        r(j,:) = R.stats(2,[1 3 10])./se; v(j,:) = (R.stats(1,[1 3 10]) - g(R.beta))./se;
    end
    T = tcheck(T, ['(u) SimStats, ' D{i,2} ': s.e. of the mean, median and 90% quantile = delta method (no covariate, covariate, spike, both)'], ...
        all(abs(r(:) - 1) < 0.06) && all(abs(v(:)) < 0.1), sprintf('s.e./delta method: %s', mat2str(r, 3)));
end

% (v) SimStats_DistFit: mean, s.d., quantiles, P(W <= 0) and P(W = 0) of every distribution against the probabilities in LL_DistFit, without
%     and with a spike and censoring at 0; mean and s.d. as integrals of P(W > x) and P(W < x)
P = {0, [20 15]; 1, [5 10]; 2, [10 12]; 3, [0.2 10 5]; 4, [10 12 6]; 5, [-10 60]; 6, [-1 1.8 5 10]; 10, 20; 11, [3 0.8]; 12, [3 0.2]; 13, [20 1.5]; 14, 20; 15, [2 10]; 16, [20 1]; 17, [0.2 20 1]; ...
    18, [20 30]; 19, [1 400]; 20, [15 12]; 21, [0.3 1.2 -5 60]; 22, [-1 1.8 -4 12]; 23, [10 20]; 31, 3; 32, [2 0.1]};
t = (-30:0.01:14)'; N = numel(t); q = [0.5 0.025 0.1 0.25 0.33 0.66 0.75 0.9 0.975]'; worst = zeros(size(P,1),1);
for i = 1:size(P,1)
    d = P{i,1};
    for c0 = 0:(d <= 6)
        for p = [0 0.3]
            [S, ~, D1] = SimStats_DistFit(d, repmat(P{i,2}',1,2), [p p], p > 0, c0 == 1);
            b = [P{i,2}, norminv(p)*ones(1,p > 0)]; ob = @(l,u) exp(LL_DistFit([l u], zeros(numel(l),0), ones(numel(l),1), d, p > 0, 0, false(numel(b),1), b, c0 == 1));
            if d < 31
                y = exp(t); Up = ob(y, Inf(N,1)); Lo = zeros(N,1); if ~c0, Lo = ob(-Inf(N,1), -y); end
                m = 0.01*sum(y.*(Up - Lo)); s = sqrt(0.01*sum(2*y.^2.*(Up + Lo)) - m^2);
                Q = D1(1,3:11)'; e = max(abs(ob(-Inf(9,1), Q) - q).*(Q ~= 0)); % (0 if the quantile falls on the mass at 0)
                Le0 = 1 - ob(realmin, Inf); if any(Q == 0), e = max([e; q(Q == 0) - Le0]); end
            else
                y = (1:3000)'; Up = ob(y, Inf(3000,1)); m = sum(Up); s = sqrt(sum((2*y-1).*Up) - m^2);
                Q = D1(1,3:11)'; e = max([0; q - ob(-Inf(9,1), Q+1); (ob(-Inf(9,1), Q) - q).*(Q > 0)]); Le0 = 1 - ob(1, Inf);
            end
            worst(i) = max([worst(i), abs(D1(1,1:2)./[m s] - 1), e, abs(D1(1,12) - Le0)]);
            if p > 0 || c0, worst(i) = max(worst(i), abs(S(1,end) - ob(0, 0))); end
        end
    end
end
T = tcheck(T, '(v) SimStats: statistics of all distributions agree with the probabilities in LL_DistFit (no mass at 0, spike, censoring, both)', all(worst < 1e-3), ...
    sprintf('largest difference %.1e (distribution %d)', max(worst), P{find(worst == max(worst), 1), 1}));

% (w) SimStats: a mean that is infinite in a part of the parameter draws (generalized Pareto, k >= 1) counts as infinitely large: it is neither
%     dropped nor replaced, and the numbers reported do not depend on how large the largest means are
z = norminv(((1:1000) - 0.5)/1000); share = [0.01 0.05 0.3 0.7]; S = zeros(4,4); ok = true;
for i = 1:4
    k = 1 + 0.1*(z - norminv(1 - share(i))); m = 20./(1 - k); m(k >= 1) = Inf;
    S(:,i) = subsref(SimStats_DistFit(17, [k; 20*ones(1,1000); zeros(1,1000)], zeros(1,1000), false, false), struct('type', '()', 'subs', {{':', 1}}));
    e = [median(m); (quantile(m,normcdf(1)) - quantile(m,normcdf(-1)))/2; quantile(m,0.025); quantile(m,0.975)]; f = isfinite(S(:,i));
    ok = ok && all(abs(S(f,i)./e(f) - 1) < 1e-9);
end
T = tcheck(T, '(w) SimStats: mean infinite in 1, 5, 30 and 70% of the parameter draws: upper limit Inf from 2.5%, s.e. Inf from 16%, value Inf from 50%', ...
    ok && isequal(isinf(S), logical([0 0 0 1; 0 0 1 1; 0 0 0 0; 0 1 1 1])), sprintf('value, s.e., limits (columns: shares) %s', mat2str(S, 4)));

% (x) SimStats: 10000 draws of the parameters by default, INPUT.SimDraws changes the number; the draws are those of mvnrnd from N(beta, ihess)
rng(532, 'twister'); w = lognrnd(3, 0.7, 400, 1); w(rand(400,1) < 0.2) = 0;
I = struct('bounds', payment_card(w, cuts, 'exact'), 'Spike', 1, 'SimStats', 1);
rng(533, 'twister'); R1 = dfit(I, 11);
I.SimDraws = 1000; rng(533, 'twister'); R2 = dfit(I, 11);
rng(533, 'twister'); b = mvnrnd(R2.beta, R2.ihess, 1000)'; S = SimStats_DistFit(11, b(1:2,:), normcdf(b(3,:)), true, false);
try
    I.SimDraws = 12.5; dfit(I, 11); refused = false;
catch
    refused = true;
end
T = tcheck(T, '(x) SimStats: INPUT.SimDraws draws of the parameters from N(beta, ihess), 10000 by default; 12.5 is refused', ...
    R1.SimDraws == 1e4 && R2.SimDraws == 1000 && isequal(R1.beta, R2.beta) && isequaln(S, R2.stats) && ~isequaln(R1.stats, R2.stats) && refused, ...
    sprintf('mean and s.e. with 10000 draws %s, with 1000 %s', mat2str(R1.stats(1:2,1)', 5), mat2str(R2.stats(1:2,1)', 5)));
end


function H = numhess(fun, x)
% central-difference Hessian of a scalar function (steps relative to the parameters)
x = x(:); k = numel(x);
h = 1e-4*max(abs(x), 1e-2);
H = zeros(k);
f0 = fun(x);
for i = 1:k
    ei = zeros(k,1); ei(i) = h(i);
    H(i,i) = (fun(x+ei) - 2*f0 + fun(x-ei))/h(i)^2;
    for j = i+1:k
        ej = zeros(k,1); ej(j) = h(j);
        H(i,j) = (fun(x+ei+ej) - fun(x+ei-ej) - fun(x-ei+ej) + fun(x-ei-ej))/(4*h(i)*h(j));
        H(j,i) = H(i,j);
    end
end
end

function [best, at] = gridmax(B, dist, spike, b1, b2)
% largest log-likelihood on the grid b1 x b2 of the two parameters
n = size(B, 1); best = -Inf; at = [NaN NaN];
for x = b1
    for y = b2
        v = sum(LL_DistFit(B, zeros(n,0), ones(n,1), dist, spike, 1, false(2,1), [x y], false));
        if v > best, best = v; at = [x y]; end
    end
end
end

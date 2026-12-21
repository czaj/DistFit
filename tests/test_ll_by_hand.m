function T = test_ll_by_hand()
% Log-likelihood contributions of LL_DistFit compared with formulas written out by hand, for each way of
% treating the mass at 0 (none, zero inflation, censoring at 0, both; continuous and discrete distributions).
% Intervals [l, u) (l paid, u not), for discrete distributions on the integers; l == u exact.

T = tnew();
tol = 1e-12;
LL = @(bounds, dist, spike, b, c0) LL_DistFit(bounds, zeros(size(bounds,1),0), ones(size(bounds,1),1), dist, spike, 0, false(numel(b),1), b, c0);

% 1. Normal, no mass at 0
mu = 2; s = 1.5; F = @(x) normcdf(x, mu, s); f = @(x) normpdf(x, mu, s);
B = [-Inf 1; 1 3; 2 2; 5 Inf; 0 0];
p = [F(1); F(3)-F(1); f(2); 1-F(5); f(0)];
T = tcheck(T, 'LL by hand: normal, no mass at 0 (intervals, exact y and exact 0 = density)', max(abs(LL(B,0,false,[mu s],false) - log(p))) < tol);

% 2. Normal + zero inflation
q = normcdf(-0.3);
B = [0 0; -1 2; 0 2; 3 3; -Inf 0; -5 -1; 1 2];
p = [q; (1-q)*(F(2)-F(-1))+q; (1-q)*(F(2)-F(0))+q; (1-q)*f(3); (1-q)*F(0); (1-q)*(F(-1)-F(-5)); (1-q)*(F(2)-F(1))];
T = tcheck(T, 'LL by hand: normal + spike ([0 0] = p, 0 in [l,u) adds p: [0 2) yes, [-Inf 0) no)', max(abs(LL(B,0,true,[mu s -0.3],false) - log(p))) < tol);

% 3. Logistic + censoring at 0 (Kristrom)
mu = 3; s = 4; F = @(x) 1./(1+exp(-(x-mu)/s)); f = @(x) exp(-(x-mu)/s)./(s*(1+exp(-(x-mu)/s)).^2);
B = [0 0; 0 4; 2 2; 4 Inf; -2 3; 1 3];
p = [F(0); F(4); f(2); 1-F(4); F(3); F(3)-F(1)];
T = tcheck(T, 'LL by hand: logistic + censoring at 0 ([0 0] = F(0); [0 4) = F(4), including the mass at 0)', max(abs(LL(B,1,false,[mu s],true) - log(p))) < tol);

% 4. Logistic + censoring at 0 + zero inflation
q = normcdf(0.4);
p = [q+(1-q)*F(0); q+(1-q)*F(4); (1-q)*f(2); (1-q)*(1-F(4)); q+(1-q)*F(3); (1-q)*(F(3)-F(1))];
T = tcheck(T, 'LL by hand: logistic + censoring + spike (zero: p + (1-p)F(0))', max(abs(LL(B,1,true,[mu s 0.4],true) - log(p))) < tol);

% 5. Lognormal hurdle (spike)
m = 2; s = 0.7; F = @(x) logncdf(x, m, s); f = @(x) lognpdf(x, m, s); q = normcdf(-0.5);
B = [0 0; 0 5; 2 2; 5 Inf; -Inf 3; 1 5];
p = [q; q+(1-q)*F(5); (1-q)*f(2); (1-q)*(1-F(5)); q+(1-q)*F(3); (1-q)*(F(5)-F(1))];
T = tcheck(T, 'LL by hand: lognormal + spike (hurdle), [0 5) includes the spike', max(abs(LL(B,11,true,[m s -0.5],false) - log(p))) < tol);

% 6. Weibull with shape < 1 (infinite density at 0) + spike: an exact zero is p, not p + density
q = normcdf(-1);
v = LL([0 0; 1 2], 13, true, [3 0.7 -1], false);
p = [q; (1-q)*(wblcdf(2,3,0.7)-wblcdf(1,3,0.7))];
T = tcheck(T, 'LL by hand: Weibull (shape 0.7) + spike, [0 0] = p (density at 0 is infinite)', max(abs(v - log(p))) < tol);

% 7. Poisson + spike (ZIP): intervals [l, u) on the integers, exact counts = pmf
lam = 2.5; q = normcdf(-0.7); F = @(x) poisscdf(x, lam); g = @(x) poisspdf(x, lam);
B = [0 0; 1 3; 0 2; 2 2; 0.5 2.5; 4 Inf; 3 5; -Inf 2];
p = [q+(1-q)*g(0); (1-q)*(F(2)-F(0)); q+(1-q)*F(1); (1-q)*g(2); (1-q)*(F(2)-F(0)); (1-q)*(1-F(3)); (1-q)*(F(4)-F(2)); q+(1-q)*F(1)];
T = tcheck(T, 'LL by hand: Poisson + spike (ZIP), [l,u) on integers: [1 3) = {1,2}, [3 5) = {3,4}, [0 2) with spike', max(abs(LL(B,31,true,[lam -0.7],false) - log(p))) < tol);

% 8. Negative binomial, no spike: the same interval semantics whatever the values
r = 3; pp = 0.4; F = @(x) nbincdf(x, r, pp);
B = [1 1; 1 2; 10 12; 0 0];
p = [nbinpdf(1,r,pp); F(1)-F(0); F(11)-F(9); nbinpdf(0,r,pp)];
T = tcheck(T, 'LL by hand: negative binomial, [1 2) = {1}, [10 12) = {10,11}', max(abs(LL(B,32,false,[r pp],false) - log(p))) < tol);

% 9. Covariates in the distribution and in the spike, observation weights
X = [0; 1; -1];
b = [1 2 -0.2 0.5 0.3 0.8]; % mu, sigma, spike, mu*X, sigma*X, spike*X
B = [0 0; 1 4; 3 3];
w = [0.5; 1; 1.5];
mui = b(1) + X*b(4); si = b(2) + X*b(5); qi = normcdf(b(3) + X*b(6));
p = [qi(1); (1-qi(2)).*(normcdf(4,mui(2),si(2))-normcdf(1,mui(2),si(2))); (1-qi(3)).*normpdf(3,mui(3),si(3))];
v = LL_DistFit(B, X, w, 0, true, 0, false(6,1), b, false);
T = tcheck(T, 'LL by hand: normal + spike with a covariate in mu, sigma and the spike, weights', max(abs(v - w.*log(p))) < tol);

% 10. Truncated normal (at 0): CDF and density
mu = 1; s = 2; Z = 1 - normcdf(-mu/s);
B = [0 0; 0 1; 2 3; 1.5 1.5; -Inf 0.5];
p = [normpdf(0,mu,s)/Z; (normcdf(1,mu,s)-normcdf(0,mu,s))/Z; (normcdf(3,mu,s)-normcdf(2,mu,s))/Z; normpdf(1.5,mu,s)/Z; (normcdf(0.5,mu,s)-normcdf(0,mu,s))/Z];
T = tcheck(T, 'LL by hand: truncated normal (truncation at 0), intervals and exact values', max(abs(LL(B,23,false,[mu s],false) - log(p))) < tol);

% 10b. Truncated normal far in the upper tail (mu = -80, sigma = 3): finite density, CDF in [0, 1]
v = LL([0.1 0.1; 0 0.2], 23, false, [-80 3], false);
lpdf = log(80/9) - 0.1*80/9 - 0.1^2/18; % log density of N(-80, 9) truncated at 0, at 0.1 (via the Mills ratio, approximately)
T = tcheck(T, 'Truncated normal far in the tail: finite log density and probability (no 0/0)', all(isfinite(v)) && abs(v(1) - lpdf) < 0.05 && v(2) < 0, sprintf('log f(0.1) %.4f (approx. %.4f), log P((0,0.2]) %.4g', v(1), lpdf, v(2)));

% 10c. Inverse Gaussian (own CDF and density, vector parameters)
m = 3; lam = 5;
x = [0.5; 2; 7];
Fig = @(x) normcdf(sqrt(lam./x).*(x/m - 1)) + exp(2*lam/m)*normcdf(-sqrt(lam./x).*(x/m + 1));
B = [x(1) x(2); x(3) x(3); x(3) Inf];
p = [Fig(x(2)) - Fig(x(1)); sqrt(lam/(2*pi*x(3)^3))*exp(-lam*(x(3)-m)^2/(2*m^2*x(3))); 1 - Fig(x(3))];
T = tcheck(T, 'LL by hand: inverse Gaussian (interval, exact value, upper tail)', max(abs(LL(B,18,false,[m lam],false) - log(p))) < 1e-10);

% 11. Johnson SU, SB, SL: CDF equals the integral of the density; random draws follow the CDF
rng(20261221, 'twister');
pars = {'SU', [0.5 1.3 2 3]; 'SB', [0.3 1.1 -1 6]; 'SL', [0.2 1.4 -1 2.5]};
for k = 1:size(pars, 1)
    t = pars{k, 1}; q = pars{k, 2};
    x = q(3) + [0.3 1.7 2.9];
    if strcmp(t, 'SU'), x = [-2 1 4]; end
    lo = q(3) + 1e-9; if strcmp(t, 'SU'), lo = -Inf; end
    I = arrayfun(@(xx) integral(@(z) JohnsonPDF(z(:), q(1), q(2), q(3), q(4), t)', lo, xx, 'AbsTol', 1e-12, 'RelTol', 1e-10), x);
    C = JohnsonCDF(x(:), q(1), q(2), q(3), q(4), t)';
    r = JohnsonRND(t, q(1), q(2), q(3), q(4), [20000 1]);
    xs = sort(r); Fe = (1:numel(xs))'/numel(xs);
    ks = max(abs(Fe - JohnsonCDF(xs, q(1), q(2), q(3), q(4), t)));
    T = tcheck(T, sprintf('Johnson %s: CDF = integral of PDF; JohnsonRND consistent with CDF (lambda ~= 1)', t), ...
        max(abs(I - C)) < 1e-7 && ks < 0.015, sprintf('max|int-CDF| = %.2g, KS = %.4f', max(abs(I - C)), ks));
end
end

function T = test_audit_fixes2()
% One check (or a few) for each correction of the audit of December 2026 (see README, "Changes of December 2026").
% Simulated data only; the letters refer to the sections below.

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
R1 = dfit(struct('bounds', [y y], 'HessEstFix', 1), 32, R.beta);
R2 = dfit(struct('bounds', [y y], 'HessEstFix', 2), 32, R.beta);
rel = max(abs(R2.std - R1.std) ./ R1.std);
T = tcheck(T, '(a) BHHH: HessEstFix = 2 (jacobianest) gives the s.e. of HessEstFix = 1 (finite differences)', ...
    R1.HessEstFix == 1 && R2.HessEstFix == 2 && rel < 1e-3, sprintf('max rel. diff. %.2g; s.e. %s', rel, mat2str(R2.std', 4)));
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

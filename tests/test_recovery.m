function T = test_recovery()
% Recovery of known parameters from simulated data (n = 5000): estimates within 3 standard errors (observed
% Hessian) of the true values. Models with a mass at 0: lognormal hurdle, Kristrom spike (logistic + censoring),
% Tobit (normal + censoring, exact observations), zero inflation + censoring (logistic), zero-inflated Poisson.

T = tnew();
n = 5000;
cuts = [0 2 5 10 20 35 50 75 100 150 250 500];

% 1. Hurdle: P(0) = 0.3, positive WTP ~ lognormal(3, 0.8); zeros known ([0 0]), positive WTP on a payment card
rng(101, 'twister');
w = lognrnd(3, 0.8, n, 1); w(rand(n,1) < 0.3) = 0;
R = dfit(struct('bounds', payment_card(w, cuts, 'exact'), 'Spike', 1), 11);
T = addcheck(T, 'Recovery: lognormal hurdle (Spike = 1), zeros [0 0], payment card', R, [3 0.8 norminv(0.3)]);

% 2. Kristrom: WTP = max(WTP*, 0), WTP* ~ logistic(10, 15); payment card, zeros answer "0": [0 2)
rng(102, 'twister');
w = max(random('Logistic', 10, 15, n, 1), 0);
R = dfit(struct('bounds', payment_card(w, cuts), 'Censor0', 1), 1);
T = addcheck(T, 'Recovery: Kristrom spike, logistic + Censor0 = 1, payment card', R, [10 15]);
R2 = dfit(struct('bounds', payment_card(w, cuts), 'Spike', 2), 1);
T = tcheck(T, 'Spike = 2 is the same model as Censor0 = 1 (identical estimates and LL)', isequal(R.beta, R2.beta) && R.fval == R2.fval);

% 3. Tobit: WTP = max(WTP*, 0), WTP* ~ normal(5, 10); exact observations (open-ended), zeros [0 0]
rng(103, 'twister');
w = max(normrnd(5, 10, n, 1), 0);
R = dfit(struct('bounds', [w w], 'Censor0', 1), 0);
T = addcheck(T, 'Recovery: Tobit, normal + Censor0 = 1, exact values (density) and zeros (F(0))', R, [5 10]);

% 4. Zero inflation + censoring: P(structural 0) = 0.2, otherwise WTP = max(WTP*, 0), WTP* ~ logistic(8, 12)
rng(104, 'twister');
w = max(random('Logistic', 8, 12, n, 1), 0); w(rand(n,1) < 0.2) = 0;
R = dfit(struct('bounds', payment_card(w, cuts, 'exact'), 'Spike', 1, 'Censor0', 1), 1);
T = addcheck(T, 'Recovery: zero inflation + censoring, logistic (Spike = 1, Censor0 = 1), zeros [0 0], payment card', R, [8 12 norminv(0.2)]);

% 5. Zero-inflated Poisson: P(structural 0) = 0.25, otherwise Poisson(3); exact counts
rng(105, 'twister');
y = poissrnd(3, n, 1); y(rand(n,1) < 0.25) = 0;
R = dfit(struct('bounds', [y y], 'Spike', 1), 31);
T = addcheck(T, 'Recovery: zero-inflated Poisson (Spike = 1), exact counts', R, [3 norminv(0.25)]);

% 5b. Zero-inflated Poisson with counts reported in classes [0 2), [2 4), [4 7), [7 Inf)
cls = [0 2 4 7];
R = dfit(struct('bounds', payment_card(y, cls), 'Spike', 1), 31);
T = addcheck(T, 'Recovery: zero-inflated Poisson, classes [0 2), [2 4), ... on the integers', R, [3 norminv(0.25)]);

% 6. Zero inflation with a covariate in the spike and in mu (logistic + censoring)
rng(106, 'twister');
x = randn(n,1);
w = max(random('Logistic', 8 + 3*x, 12, n, 1), 0); w(rand(n,1) < normcdf(-0.8 + 0.5*x)) = 0;
R = dfit(struct('bounds', payment_card(w, cuts, 'exact'), 'X', x, 'Spike', 1, 'Censor0', 1, 'BActive', [1 1 1 1 0 1]), 1);
T = addcheck(T, 'Recovery: logistic + censoring + spike, covariate in mu and spike (sigma covariate fixed at 0)', R, [8 12 -0.8 3 0 0.5]);
end


function T = addcheck(T, name, R, btrue)
b = R.beta(:)'; se = R.std(:)';
act = ~isnan(se);
z = (b(act) - btrue(act)) ./ se(act);
detail = sprintf('estimates %s, true %s, z %s, exit flag %d, HessEstFix %d', mat2str(b, 4), mat2str(btrue, 4), mat2str(z, 3), R.flag, R.HessEstFix);
T = tcheck(T, name, all(abs(z) < 3) && R.flag > 0 && R.HessEstFix == 3, detail);
end

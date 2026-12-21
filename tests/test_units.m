function T = test_units()
% Invariance to the units of WTP: multiplying all bounds by 100 multiplies location and scale parameters by 100,
% leaves the spike unchanged, and changes LL only by -n_density*log(100), where n_density is the number of
% observations that contribute a density (exact values other than zeros with a mass at 0).

T = tnew();
n = 3000;
cuts = [0 2 5 10 20 35 50 75 100 150 250 500];

% intervals: zero inflation + censoring, logistic (all contributions are probabilities)
rng(201, 'twister');
w = max(random('Logistic', 8, 12, n, 1), 0); w(rand(n,1) < 0.2) = 0;
B = payment_card(w, cuts, 'exact');
R1 = dfit(struct('bounds', B, 'Spike', 1, 'Censor0', 1), 1);
R2 = dfit(struct('bounds', 100*B, 'Spike', 1, 'Censor0', 1), 1);
rel = max(abs([R2.beta(1:2)/100; R2.beta(3)] - R1.beta) ./ max(abs(R1.beta), 1));
dLL = R2.fval - R1.fval;
T = tcheck(T, 'Units x100, payment card (zero inflation + censoring): mu, sigma x100, spike unchanged, same LL', ...
    rel < 1e-4 && abs(dLL) < 1e-6*abs(R1.fval), sprintf('max rel. diff. %.2g, LL diff %.2g', rel, dLL));

% exact values: Tobit (normal + censoring); zeros are probabilities, positive values densities
rng(202, 'twister');
w = max(normrnd(5, 10, n, 1), 0);
R1 = dfit(struct('bounds', [w w], 'Censor0', 1), 0);
R2 = dfit(struct('bounds', 100*[w w], 'Censor0', 1), 0);
rel = max(abs(R2.beta/100 - R1.beta) ./ max(abs(R1.beta), 1));
nd = sum(w > 0);
dLL = R2.fval - R1.fval;
T = tcheck(T, 'Units x100, exact values (Tobit): parameters x100, LL differs by -n_density*log(100)', ...
    rel < 1e-4 && abs(dLL + nd*log(100)) < 1e-6*abs(R1.fval), sprintf('max rel. diff. %.2g, LL diff %.6f, -n_density*log(100) = %.6f', rel, dLL, -nd*log(100)));

% exact values divided by 100: densities above 1 must not be capped (only probabilities are)
R3 = dfit(struct('bounds', [w w]/100, 'Censor0', 1), 0);
rel = max(abs(R3.beta*100 - R1.beta) ./ max(abs(R1.beta), 1));
dLL = R3.fval - R1.fval;
T = tcheck(T, 'Units /100, exact values (Tobit, densities > 1): parameters /100, LL differs by +n_density*log(100)', ...
    rel < 1e-4 && abs(dLL - nd*log(100)) < 1e-6*abs(R1.fval), sprintf('max rel. diff. %.2g, LL diff %.6f, n_density*log(100) = %.6f', rel, dLL, nd*log(100)));

% exact values with zero inflation, lognormal hurdle: mu + log(100), sigma and spike unchanged
rng(203, 'twister');
w = lognrnd(2, 0.6, n, 1); w(rand(n,1) < 0.3) = 0;
R1 = dfit(struct('bounds', [w w], 'Spike', 1), 11);
R2 = dfit(struct('bounds', 100*[w w], 'Spike', 1), 11);
d = [R2.beta(1) - log(100); R2.beta(2:3)] - R1.beta;
nd = sum(w > 0);
dLL = R2.fval - R1.fval;
T = tcheck(T, 'Units x100, lognormal hurdle with exact values: mu + log(100), sigma and spike unchanged, LL - n_density*log(100)', ...
    max(abs(d)) < 1e-4 && abs(dLL + nd*log(100)) < 1e-6*abs(R1.fval), sprintf('max diff. %.2g, LL diff %.6f vs %.6f', max(abs(d)), dLL, -nd*log(100)));
end

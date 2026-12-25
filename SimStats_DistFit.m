function [stats, stats_out, StatsDraws] = SimStats_DistFit(dist, bDist, pSpike, Spike, Censor0)
% Descriptive statistics of the fitted distribution of observed WTP (DistFit with INPUT.SimStats = 1). Only the parameters are drawn
% at random; for each draw of the parameters the statistics are computed from the distribution itself, not from random values of WTP.
%
% dist    - distribution code (see DistFit)
% bDist   - numDistParam x R matrix: R draws of the distribution parameters (covariates at their weighted means)
% pSpike  - R draws of the spike probability (used with Spike)
% Spike   - zero inflation: WTP = 0 with probability pSpike
% Censor0 - censoring at 0: observed WTP = max(WTP*,0) (dist 0-6)
%
% stats      - columns: mean, s.d., median, quantiles 0.025, 0.1, 0.25, 0.33, 0.66, 0.75, 0.9, 0.975, P(WTP <= 0), with Spike the spike
%              probability, with Spike or Censor0 P(WTP = 0); rows (over the parameter draws):
%              value  - median
%              s.e.   - standard deviation; for the mean and the s.d. of WTP half the distance between the 15.87% and the 84.13% quantile,
%                       which is the same if the draws are normally distributed. Their standard deviation can depend on a few draws and
%                       does not exist if some are infinite (the mean of a generalized Pareto distribution for k >= 1)
%              limits - 2.5% and 97.5% quantiles
%              Inf    - the mean or the s.d. is infinite in so many parameter draws: value - half of them, s.e. - 16%, upper limit - 2.5%
%              NaN    - s.e. of a mean or s.d. that is infinite in more than 84% of the draws
% stats_out  - the same as a cell array with headings
% StatsDraws - R x 12 matrix: the first 12 columns for each parameter draw (Inf: infinite; NaN: parameters outside the parameter space,
%              e.g. sigma < 0, which are left out of all statistics)

R = size(bDist,2);
if Spike
    p = pSpike(:)';
else
    p = zeros(1,R);
end

% mean and variance of WTP without the spike, W
M = NaN(1,R);
V = NaN(1,R);
for i = 1:R
    M(i) = MeanWTP(dist,bDist(:,i),Censor0);
    if ~isnan(M(i))
        V(i) = VarWTP(dist,bDist(:,i),Censor0,M(i));
    end
end
Valid = ~isnan(M); % draws inside the parameter space

% with the spike: E(WTP) = (1-p)*E(W), Var(WTP) = (1-p)*Var(W) + p*(1-p)*E(W)^2
Mean = M;
if Spike
    Mean = (1-p).*M;
end
Sd = sqrt((1-p).*(V + p.*M.^2));
Sd(isinf(V)) = Inf; % (not NaN from 0*Inf)
Sd(Valid & p == 1) = 0;

% quantiles
q = [0.5; 0.025; 0.1; 0.25; 0.33; 0.66; 0.75; 0.9; 0.975];
Q = NaN(numel(q),R);
Q(:,Valid) = QuantWTP(dist,q,bDist(:,Valid),p(Valid),Censor0);

% P(WTP <= 0) and P(WTP = 0)
F0 = NaN(1,R); % P(WTP* <= 0)
F0(Valid) = CDF0(dist,bDist(:,Valid));
PLe0 = p + (1-p).*F0;
if Censor0 || any(dist == [31,32]) % discrete: WTP* <= 0 is WTP* = 0
    PEq0 = PLe0;
else
    PEq0 = p;
    PEq0(~Valid) = NaN;
end

StatsDraws = [Mean', Sd', Q', PLe0'];
stats_out(1,2:7+6) = {'mean','s.d.','median','q0.025','q0.1','q0.25','q0.33','q0.66','q0.75','q0.9','q0.975','p(W <= 0)'};
stats = NaN(4,12);
for j = 1:12
    D = sort(StatsDraws(Valid,j));
    D(isnan(D)) = [];
    if isempty(D)
        continue
    end
    if j <= 2
        se = (QuantDraws(D,normcdf(1)) - QuantDraws(D,normcdf(-1)))/2;
    else
        se = std(D);
    end
    stats(:,j) = [median(D); se; QuantDraws(D,0.025); QuantDraws(D,0.975)];
end
if Spike % probability of the spike (structural zero), column 13
    stats = [stats, [median(pSpike); std(pSpike); quantile(pSpike,0.025); quantile(pSpike,0.975)]];
    stats_out(1,end+1) = {'p.spike'};
end
if Spike || Censor0 % model with a mass at 0: probability of WTP = 0 (last column)
    stats = [stats, [nanmedian(PEq0); nanstd(PEq0); quantile(PEq0,0.025); quantile(PEq0,0.975)]];
    stats_out(1,end+1) = {'p(W = 0)'};
end
stats_out(2:5,1) = {'value','s.e.','lower 95% c.i.','upper 95% c.i.'};
stats_out(2:5,2:size(stats,2)+1) = num2cell(stats);



function x = QuantDraws(D,q)
% quantile q of the sorted values D, as quantile(D,q), but with infinite values among them
n = numel(D);
r = q*n + 0.5;
k = min(max(floor(r),1),n);
x = D(k);
w = r - k;
if w > 0 && k < n && D(k+1) > D(k)
    x = D(k) + w*(D(k+1) - D(k));
end



function Q = QuantWTP(dist,q,b,p,Censor0)
% quantiles q (column) of observed WTP for the columns of b: WTP = 0 with probability p, otherwise W (WTP* or max(WTP*,0));
% a quantile is negative if q < P(WTP < 0), 0 if it falls on the mass at 0, positive otherwise
R = size(b,2);
Q = zeros(numel(q),R);
q = repmat(q,[1,R]);
p = repmat(p,[size(q,1),1]);
qPos = (q-p)./(1-p); % the spike lies below the positive values
qPos(p >= q) = 0;
x = InvCDF(dist,qPos,b);
I = qPos > 0 & x > 0;
Q(I) = x(I);
if ~Censor0 && any(dist == [0:6,17,21,22]) % distributions that can have negative values, which lie below the spike
    qNeg = q./(1-p);
    x = InvCDF(dist,qNeg,b);
    I = qNeg < 1 & x < 0;
    Q(I) = x(I);
end



function x = InvCDF(dist,q,b)
% inverse CDF of WTP* at q (m x R) for parameters b (numDistParam x R); 0 where q is not in (0,1)
x = zeros(size(q));
I = q > 0 & q < 1;
q = q(I);
P = NaN(numel(q),4);
for k = 1:size(b,1)
    bk = repmat(b(k,:),[size(I,1),1]);
    P(:,k) = bk(I);
end
b1 = P(:,1); b2 = P(:,2); b3 = P(:,3); b4 = P(:,4);
switch dist
    case 0 % Normal
        y = b1 + b2.*norminv(q);
    case 1 % Logistic
        y = b1 + b2.*(log(q) - log1p(-q));
    case 2 % Extreme Value
        y = b1 + b2.*log(-log1p(-q));
    case 3 % Generalized Extreme Value % k, sigma, mu
        y = b3 + b2.*BoxCoxInv(-log(-log(q)),b1);
    case 4 % tLocationScale
        y = b1 + b2.*tinv(q,b3);
    case 5 % Uniform
        y = b1 + (b2-b1).*q;
    case 6 % Johnson SU % gamma, delta, xi, lambda
        y = b3 + b4.*sinh((norminv(q)-b1)./b2);
    case 10 % Exponential
        y = -b1.*log1p(-q);
    case 11 % Lognormal
        y = exp(b1 + b2.*norminv(q));
    case 12 % Loglogistic
        y = exp(b1 + b2.*(log(q) - log1p(-q)));
    case 13 % Weibull
        y = b1.*(-log1p(-q)).^(1./b2);
    case 14 % Rayleigh
        y = b1.*sqrt(-2*log1p(-q));
    case 15 % Gamma
        y = b2.*gammaincinv(q,b1);
    case 16 % BirnbaumSaunders % beta, gamma
        z = b2.*norminv(q)/2;
        y = b1.*(abs(z) + sqrt(z.^2+1)).^(2*sign(z)); % beta*(z + sqrt(z^2+1))^2, without cancellation for z < 0
    case 17 % Generalized Pareto % k, sigma, theta
        y = b3 + b2.*BoxCoxInv(-log1p(-q),b1);
    case 18 % InverseGaussian % mu, lambda
        y = InvGaussInv(q,b1,b2);
    case 19 % Nakagami % mu, omega
        y = sqrt(b2./b1.*gammaincinv(q,b1));
    case 20 % Rician % s, sigma
        y = RicianInv(q,b1,b2);
    case 21 % Johnson SB
        y = b3 + b4./(1 + exp(-(norminv(q)-b1)./b2));
    case 22 % Johnson SL
        y = b3 + b4.*exp((norminv(q)-b1)./b2);
    case 23 % Truncated normal
        y = TruncNormInv(q,b1,b2);
    case 31 % Poisson
        y = DiscreteInv(q,@(n,J) gammainc(b1(J),n+1,'upper'));
    case 32 % Negative Binomial % R, P
        y = DiscreteInv(q,@(n,J) betainc(b2(J),b1(J),n+1));
end
x(I) = y;



function y = BoxCoxInv(x,k)
% (exp(k*x) - 1)/k, x for k = 0
y = x;
I = k ~= 0;
y(I) = expm1(k(I).*x(I))./k(I);



function x = InvGaussInv(q,mu,lambda)
% inverse CDF of the inverse Gaussian distribution (mean mu, shape lambda) by bisection of log(x)
f = lambda./mu; % for x/mu: mean 1, shape f
CDF = @(y) normcdf(sqrt(f./y).*(y-1)) + 0.5*exp(-f.*(y-1).^2./(2*y)).*erfcx(sqrt(f./(2*y)).*(y+1));
hi = log(1./(1-q)); % Markov's inequality: P(x >= y) <= 1/y
z = -norminv(q/2); % 2*Phi(-sqrt(f/y)*(1-y)) >= CDF(y) for y < 1
lo = 2*log(2./(z./sqrt(f) + sqrt(z.^2./f + 4)));
for it = 1:60
    y = (lo+hi)/2;
    I = CDF(exp(y)) < q;
    lo(I) = y(I);
    hi(~I) = y(~I);
end
x = mu.*exp((lo+hi)/2);



function x = RicianInv(q,s,sigma)
% inverse CDF of the Rician distribution, the distance from 0 of a bivariate normal with mean (s,0) and standard deviations sigma: Newton
% steps with bisection (MATLAB's ncx2inv gives the same values, but takes half a minute for 1000 draws)
r = s./sigma;
z = norminv(q);
x = r + z + 1./(2*r) - z./(4*r.^2); % for large r, with an error below 1e-6 of x
K = find(r < 50);
if ~isempty(K)
    k = (1:199)./sqrt(4*(1:199).^2-1); % 200 nodes and weights of Gauss-Legendre quadrature on [-pi/2,pi/2]
    [U,T] = eig(diag(k,1) + diag(k,-1));
    t = diag(T)'*pi/2;
    w = U(1,:)'.^2*pi;
    l = r.^2; % starting values: approximation of Sankaran to the noncentral chi-square distribution of x^2
    h = 1 - 2*(2+l).*(2+3*l)./(3*(2+2*l).^2);
    c = (2+2*l)./(2+l).^2;
    m = (h-1).*(1-3*h);
    y = sqrt((2+l).*max(1 + h.*c.*(h-1-0.5*(2-h).*m.*c) + z.*h.*sqrt(2*c).*(1+0.5*m.*c),1e-6).^(1./h));
    lo = zeros(size(q));
    hi = r + sqrt(-2*log1p(-q)); % |(r,0) + Z| <= r + |Z|
    for i0 = 0:1e4:numel(K)-1 % blocks, to limit the memory
        I = K(i0+1:min(i0+1e4,end));
        for it = 1:100
            yI = min(y(I),hi(I));
            F = (normpdf(yI*sin(t) - repmat(r(I),[1,200])).*erf(yI*cos(t)/sqrt(2)).*(yI*cos(t)))*w - q(I); % CDF: integral over the angle
            lo(I(F < 0)) = yI(F < 0);
            hi(I(F >= 0)) = yI(F >= 0);
            yN = yI - F./(yI.*exp(-(yI-r(I)).^2/2).*besseli(0,r(I).*yI,1));
            J = ~(yN > lo(I) & yN < hi(I));
            mid = (lo(I)+hi(I))/2;
            yN(J) = mid(J);
            y(I) = yN;
            x(I) = yN;
            I = I(abs(yN-yI) > 1e-10*(1+yN));
            if isempty(I)
                break
            end
        end
    end
end
x = sigma.*x;



function x = TruncNormInv(q,mu,sigma)
% inverse CDF of N(mu,sigma^2) truncated to [0,Inf)
a = -mu./sigma; % truncation point of the standard normal
x = max(mu - sigma.*norminv((1-q).*normcdf(-a)),0);
I = a > 20; % far in the tail: solves a*y + y^2/2 = -log(1-q) + log(erfcx((a+y)/sqrt(2))/erfcx(a/sqrt(2))), y = x/sigma
a = a(I);
E0 = -log1p(-q(I));
E = E0;
for it = 1:8
    y = 2*E./(sqrt(a.^2 + 2*E) + a);
    E = E0 + log(erfcx((a+y)/sqrt(2))./erfcx(a/sqrt(2)));
end
x(I) = sigma(I).*y;



function n = DiscreteInv(q,CDF)
% smallest integer n >= 0 with CDF(n) >= q (by bisection; above 1e15 to the precision of the numbers)
hi = ones(size(q));
I = CDF(hi,true(size(q))) < q;
while any(I)
    hi(I) = 2*hi(I) + 1;
    I(I) = CDF(hi(I),I) < q(I);
end
lo = -ones(size(q));
I = hi - lo > 1;
while any(I)
    n = floor((lo+hi)/2);
    J = I;
    J(I) = CDF(n(I),I) >= q(I);
    hi(J) = n(J);
    lo(I & ~J) = n(I & ~J);
    I = hi - lo > max(1,4*eps(hi));
end
n = hi;



function F = CDF0(dist,b)
% P(WTP* <= 0) for the columns of b
F = zeros(1,size(b,2));
o = zeros(size(b,2),1);
switch dist
    case 0 % Normal
        F = normcdf(-b(1,:)./b(2,:));
    case 1 % Logistic
        F = 1./(1 + exp(b(1,:)./b(2,:)));
    case 2 % Extreme Value
        F = -expm1(-exp(-b(1,:)./b(2,:)));
    case 3 % Generalized Extreme Value
        F = gevcdf(0,b(1,:),b(2,:),b(3,:));
    case 4 % tLocationScale
        F = tcdf(-b(1,:)./b(2,:),b(3,:));
    case 5 % Uniform
        F = min(max(-b(1,:)./(b(2,:)-b(1,:)),0),1);
    case 6 % Johnson SU
        F = JohnsonCDF(o,b(1,:)',b(2,:)',b(3,:)',b(4,:)','SU')';
    case 17 % Generalized Pareto
        F = gpcdf(0,b(1,:),b(2,:),b(3,:));
    case 21 % Johnson SB
        F = JohnsonCDF(o,b(1,:)',b(2,:)',b(3,:)',b(4,:)','SB')';
    case 22 % Johnson SL
        F = JohnsonCDF(o,b(1,:)',b(2,:)',b(3,:)',b(4,:)','SL')';
    case 31 % Poisson
        F = exp(-b(1,:));
    case 32 % Negative Binomial
        F = b(2,:).^b(1,:);
end



function m = MeanWTP(dist,b,Censor0)
% mean of WTP for the distribution parameters b, with Censor0 = 1 of max(WTP*,0); Inf if it is infinite (t location-scale with
% nu <= 1: if it does not exist), NaN for parameters outside the parameter space
m = NaN;
if ~Censor0
    switch dist
        case {0,1} % Normal, Logistic
            if b(2) > 0, m = b(1); end
        case 2 % Extreme Value
            m = evstat(b(1),b(2));
        case 3 % Generalized Extreme Value
            m = gevstat(b(1),b(2),b(3));
        case 4 % tLocationScale
            if b(2) > 0 && b(3) > 1, m = b(1); elseif b(2) > 0 && b(3) > 0, m = Inf; end
        case 5 % Uniform
            m = unifstat(b(1),b(2));
        case 6 % Johnson SU
            if b(2) > 0 && b(4) > 0, m = b(3) - b(4)*exp(1/(2*b(2)^2))*sinh(b(1)/b(2)); end
        case 10 % Exponential
            m = expstat(b(1));
        case 11 % Lognormal
            m = lognstat(b(1),b(2));
        case 12 % Loglogistic
            if b(2) >= 1, m = Inf; elseif b(2) > 0, m = exp(b(1))*pi*b(2)/sin(pi*b(2)); end
        case 13 % Weibull
            m = wblstat(b(1),b(2));
        case 14 % Rayleigh
            m = raylstat(b(1));
        case 15 % Gamma
            m = gamstat(b(1),b(2));
        case 16 % BirnbaumSaunders
            if b(1) > 0 && b(2) > 0, m = b(1)*(1 + b(2)^2/2); end
        case 17 % Generalized Pareto
            m = gpstat(b(1),b(2),b(3));
        case 18 % InverseGaussian
            if b(1) > 0 && b(2) > 0, m = b(1); end
        case 19 % Nakagami
            if b(1) > 0 && b(2) > 0, m = exp(gammaln(b(1)+0.5) - gammaln(b(1)))*sqrt(b(2)/b(1)); end
        case 20 % Rician
            if b(1) >= 0 && b(2) > 0, x = b(1)^2/(4*b(2)^2); m = b(2)*sqrt(pi/2)*((1+2*x)*besseli(0,x,1) + 2*x*besseli(1,x,1)); end
        case 21 % Johnson SB
            if b(2) > 0 && b(4) > 0, m = b(3) + b(4)*integral(@(z) normpdf(z)./(1 + exp(-(z - b(1))/b(2))),-Inf,Inf); end
        case 22 % Johnson SL
            if b(2) > 0 && b(4) > 0, m = b(3) + b(4)*exp(1/(2*b(2)^2) - b(1)/b(2)); end
        case 23 % Truncated normal
            if b(2) > 0, m = b(1) + b(2)*sqrt(2/pi)/erfcx(-b(1)/b(2)/sqrt(2)); end
        case 31 % Poisson
            if b(1) > 0, m = b(1); end
        case 32 % Negative Binomial
            m = nbinstat(b(1),b(2));
    end
else % E[max(WTP*,0)]
    switch dist
        case 0
            if b(2) > 0, z = b(1)/b(2); m = b(1)*normcdf(z) + b(2)*normpdf(z); end
        case 1
            if b(2) > 0, z = b(1)/b(2); m = b(2)*(max(z,0) + log1p(exp(-abs(z)))); end
        case 2
            if b(2) > 0, m = b(2)*expint(exp(-b(1)/b(2))); end
        case 3 % t = -log(F(WTP*)) is exponential with mean 1; WTP* > 0 for t < t0
            k = b(1); s = b(2); mu = b(3);
            if s > 0 && abs(k) < 1e-7
                t0 = exp(mu/s); m = mu*(1-exp(-t0)) + s*(-psi(1) + expint(t0));
                if t0 < 700, m = m + mu*exp(-t0); end % exp(-t0)*log(t0)
            elseif s > 0
                if 1 - k*mu/s > 0, t0 = (1 - k*mu/s)^(-1/k); elseif k > 0, t0 = Inf; else, t0 = 0; end
                if t0 == 0, m = 0; elseif k >= 1, m = Inf; else, m = (mu - s/k)*(1-exp(-t0)) + s/k*gamma(1-k)*gammainc(t0,1-k); end
            end
        case 4
            if b(2) > 0 && b(3) > 1e7
                m = MeanWTP(0,b(1:2),true); % normal
            elseif b(2) > 0 && b(3) > 1
                a = -b(1)/b(2); m = b(1)*tcdf(-a,b(3)) + b(2)*tpdf(a,b(3))*(b(3) + a^2)/(b(3) - 1);
            elseif b(2) > 0 && b(3) > 0
                m = Inf;
            end
        case 5
            if b(2) > b(1), m = (max(b(2),0)^2 - max(b(1),0)^2)/(2*(b(2) - b(1))); end
        case 6
            if b(2) > 0 && b(4) > 0
                z = b(1) + b(2)*asinh(-b(3)/b(4)); % WTP* > 0 above this value of the standard normal
                m = b(3)*normcdf(-z) + b(4)/2*(exp(1/(2*b(2)^2) - b(1)/b(2))*normcdf(1/b(2) - z) - exp(1/(2*b(2)^2) + b(1)/b(2))*normcdf(-1/b(2) - z));
            end
    end
end



function v = VarWTP(dist,b,Censor0,m)
% variance of WTP for the distribution parameters b (inside the parameter space), with Censor0 = 1 of max(WTP*,0); m is the mean
% (MeanWTP); Inf if the variance is infinite
v = NaN;
if ~isfinite(m)
    v = Inf;
elseif ~Censor0
    switch dist
        case 0 % Normal
            v = b(2)^2;
        case 1 % Logistic
            v = (pi*b(2))^2/3;
        case 2 % Extreme Value
            v = (pi*b(2))^2/6;
        case 3 % Generalized Extreme Value
            [~,v] = gevstat(b(1),b(2),b(3));
        case 4 % tLocationScale
            if b(3) > 2, v = b(2)^2*b(3)/(b(3)-2); else, v = Inf; end
        case 5 % Uniform
            v = (b(2)-b(1))^2/12;
        case 6 % Johnson SU
            w = exp(1/b(2)^2); v = b(4)^2/2*expm1(1/b(2)^2)*(w*cosh(2*b(1)/b(2)) + 1);
        case 10 % Exponential
            v = b(1)^2;
        case 11 % Lognormal
            v = exp(2*b(1) + b(2)^2)*expm1(b(2)^2);
        case 12 % Loglogistic
            if b(2) < 0.5, x = pi*b(2); v = exp(2*b(1))*(2*x/sin(2*x) - (x/sin(x))^2); else, v = Inf; end
        case 13 % Weibull
            [~,v] = wblstat(b(1),b(2));
        case 14 % Rayleigh
            [~,v] = raylstat(b(1));
        case 15 % Gamma
            v = b(1)*b(2)^2;
        case 16 % BirnbaumSaunders
            v = (b(1)*b(2))^2*(1 + 5*b(2)^2/4);
        case 17 % Generalized Pareto
            [~,v] = gpstat(b(1),b(2),b(3));
        case 18 % InverseGaussian
            v = b(1)^3/b(2);
        case 19 % Nakagami
            v = b(2) - m^2;
        case 20 % Rician
            if b(1) < 1e3*b(2), v = 2*b(2)^2 + b(1)^2 - m^2; else, v = b(2)^2; end
        case 21 % Johnson SB
            g = @(z) 1./(1 + exp(-(z - b(1))/b(2))) - (m - b(3))/b(4);
            v = b(4)^2*integral(@(z) g(z).^2.*normpdf(z),-Inf,Inf);
        case 22 % Johnson SL
            v = b(4)^2*exp(1/b(2)^2 - 2*b(1)/b(2))*expm1(1/b(2)^2);
        case 23 % Truncated normal
            a = -b(1)/b(2); % truncation point of the standard normal
            if a > 100 % far in the tail: expansion in 1/a, without cancellation
                v = (b(2)/a)^2*(1 - 6/a^2 + 50/a^4);
            else
                h = sqrt(2/pi)/erfcx(a/sqrt(2)); v = b(2)^2*(1 + a*h - h^2);
            end
        case 31 % Poisson
            v = b(1);
        case 32 % Negative Binomial
            v = b(1)*(1-b(2))/b(2)^2;
    end
else % E[max(WTP*,0)^2] - m^2
    switch dist
        case 0
            z = b(1)/b(2);
            if z > 8, v = b(2)^2; else, v = (b(1)^2 + b(2)^2)*normcdf(z) + b(1)*b(2)*normpdf(z) - m^2; end
        case 1
            z = b(1)/b(2);
            if z > 35, v = (pi*b(2))^2/3; else, v = 2*b(2)^2*integral(@(x) x./(1 + exp(x-z)),0,Inf) - m^2; end
        case 2 % WTP* = mu + sigma*log(t), t exponential with mean 1; WTP* > 0 for t > t0
            t0 = exp(-b(1)/b(2));
            if t0 < 1e-15, v = (pi*b(2))^2/6; else, v = b(2)^2*exp(-t0)*integral(@(t) log1p(t/t0).^2.*exp(-t),0,Inf) - m^2; end
        case 3 % t = -log(F(WTP*)) is exponential with mean 1; WTP* > 0 for t < t0
            k = b(1); s = b(2); mu = b(3);
            if k >= 0.5
                v = Inf;
            else
                if k == 0, t0 = exp(mu/s); elseif 1 - k*mu/s > 0, t0 = exp(-log1p(-k*mu/s)/k); elseif k > 0, t0 = Inf; else, t0 = 0; end
                if abs(k) < 1e-3
                    v = integral(@(t) (mu + s*BoxCoxInv(-log(t),repmat(k,size(t)))).^2.*exp(-t),0,min(t0,700)) - m^2;
                else
                    a = mu - s/k; c = s/k;
                    v = -a^2*expm1(-t0) + 2*a*c*gamma(1-k)*gammainc(t0,1-k) + c^2*gamma(1-2*k)*gammainc(t0,1-2*k) - m^2;
                end
            end
        case 4
            if b(3) > 1e7
                v = VarWTP(0,b(1:2),true,m); % normal
            elseif b(3) > 2
                n = b(3); a = -b(1)/b(2); % moments of the standard t distribution above a
                m1 = tpdf(a,n)*(n + a^2)/(n - 1); m2 = n*(n - 1)/(n - 2)*tcdf(-a*sqrt((n-2)/n),n-2) - n*tcdf(-a,n);
                v = b(1)^2*tcdf(-a,n) + 2*b(1)*b(2)*m1 + b(2)^2*m2 - m^2;
            else
                v = Inf;
            end
        case 5
            v = (max(b(2),0)^3 - max(b(1),0)^3)/(3*(b(2) - b(1))) - m^2;
        case 6 % WTP* = xi + lambda*sinh((Z-gamma)/delta) > 0 for Z above z
            d = b(2); z = b(1) + d*asinh(-b(3)/b(4));
            e = @(c) exp(c^2/(2*d^2) - c*b(1)/d)*normcdf(c/d - z); % E[exp(c*(Z-gamma)/delta); Z > z]
            v = b(3)^2*normcdf(-z) + b(3)*b(4)*(e(1) - e(-1)) + b(4)^2*(e(2) + e(-2) - 2*normcdf(-z))/4 - m^2;
    end
end
v = max(v,0);

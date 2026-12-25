function f = LL_DistFit(bounds, X, weights, dist, Spike, RealMin, ExpB, b0, Censor0)
% Log-likelihood contributions (weighted) of the DistFit models.
%
% bounds  - n x 2 matrix [l u] of the observed WTP:
%           l == u  exact observation (e.g. open-ended question) - density f(y) (pmf for discrete distributions)
%           l <  u  interval [l, u): l is paid, u is not (payment card, dichotomous choice); for discrete
%                   distributions (Poisson, negative binomial) the integers ceil(l), ..., ceil(u)-1;
%                   l = -Inf and u = Inf are allowed
% X       - n x numX covariates of all distribution parameters (and of the spike)
% weights - n x 1 observation weights
% dist    - distribution code (see DistFit)
% Spike   - zero inflation: with probability p = Phi(b_spike + X*b_spike_cov) WTP = 0 (structural zero)
% RealMin - 1: probabilities floored at eps before taking logs (default in DistFit), 0: no floor
% ExpB    - parameters entering as exp(b)
% b0      - parameter vector
% Censor0 - censoring at 0 (observed WTP = max(WTP*,0)): P(WTP = 0) includes F(0); continuous distributions
%           defined on the whole real line only (dist 0-6)
%
% Probability of an observation, with F, f the CDF and density (pmf) of the latent WTP* and p the spike probability
% (p = 0 without Spike); Fc(t) = P(observed WTP < t): F(t), and with censoring 0 for t <= 0:
%   interval l < u, continuous:  (1-p)*[Fc(u) - Fc(l)] + p*1{l <= 0 < u}
%   interval l < u, discrete:    (1-p)*[F(ceil(u)-1) - F(ceil(l)-1)] + p*1{l <= 0 < u}
%   exact y, continuous:         (1-p)*f(y), except y = 0 in a model with a mass at 0 (Spike or Censor0):
%                                p + (1-p)*F(0) with censoring, p without censoring
%   exact y, discrete:           (1-p)*pmf(y) + p*1{y = 0}

if nargin < 9 || isempty(Censor0)
    Censor0 = false;
end

b0 = b0(:);

b0(ExpB) = exp(b0(ExpB));

numDistParam = 1*any(dist == [10,14,31]) + 2*any(dist == [0:2,5,11:13,15,16,18:20,23,32]) + 3*any(dist == [3,4,17]) + 4*any(dist == [6,21:22]);

numX = size(X,2);
n = size(bounds,1);

if Spike
    bSpike = b0(numDistParam+1);
    if numX > 0 % Spike and X
        bDist0 = b0(1:numDistParam);
        bCovDist = b0(numDistParam+1+1:numDistParam*(1+numX)+1);
        bDist(n,numDistParam) = 0;
        for i = 1:numDistParam
            bDist(:,i) = bDist0(i) + X*bCovDist(numX*(i-1)+1:numX*i);
        end
        bCovSpike = b0(numDistParam*(1+numX)+1+1:(numDistParam+1)*(1+numX));
        pSpike = normcdf(bSpike+X*bCovSpike);
    else % Spike only
        bDist = repmat(b0(1:numDistParam)',[n,1]); % distribution parameters
        pSpike = repmat(normcdf(bSpike),[n,1]);
    end
else
    if numX > 0 % X only
        bDist0 = b0(1:numDistParam);
        bCovDist = b0(numDistParam+1:numDistParam*(1+numX));
        bDist(n,numDistParam) = 0;
        for i = 1:numDistParam
            bDist(:,i) = bDist0(i) + X*bCovDist(numX*(i-1)+1:numX*i);
        end
    else % baseline distribution only
        bDist = repmat(b0(1:numDistParam)',[n,1]); % distribution parameters
    end
    pSpike = zeros(n,1);
end

l = bounds(:,1);
u = bounds(:,2);
Exact = (l == u);

Dens = false(n,1); % observations contributing a density
if any(dist == [31,32]) % discrete: intervals [l, u) on the integers, P(ceil(l) <= WTP <= ceil(u)-1); exact y: pmf(y)
    Fl = DistCDF(dist,ceil(l)-1,bDist);
    dp = DistCDF(dist,ceil(u)-1,bDist) - Fl;
    Up = ~Exact & Fl > 0.5; % intervals in the upper tail: from the upper-tail probabilities (see the continuous case)
    if any(Up)
        dp(Up) = DistCDF(dist,ceil(l(Up))-1,bDist(Up,:),'upper') - DistCDF(dist,ceil(u(Up))-1,bDist(Up,:),'upper');
    end
    if any(Exact)
        dp(Exact) = DistPDF(dist,u(Exact),bDist(Exact,:)); % pmf (0 for non-integer y); not F(y) - F(y-1), which has no digits left for a count far in the upper tail
    end
    Hit0 = (~Exact & (l <= 0) & (u > 0)) | (Exact & (u == 0)); % 0 in [l, u), or an exact zero
else % continuous: intervals [l, u)
    dp = zeros(n,1);
    Fu = DistCDF(dist,u,bDist);
    Fl = DistCDF(dist,l,bDist);
    Zero0 = Exact & (u == 0) & (Spike || Censor0); % exact zero in a model with a mass at 0: a probability, not a density
    if Censor0 % observed WTP = max(WTP*,0): P(observed WTP < t) = 0 for t <= 0, F(t) for t > 0
        F0 = Fu(Zero0); % F(0) for the exact zeros
        Fu(u <= 0) = 0;
        Fl(l <= 0) = 0;
    end
    dp(~Exact) = Fu(~Exact) - Fl(~Exact);
    % Intervals in the upper tail: F(u) - F(l) is a difference of two numbers close to 1, which moves in steps of
    % 1.1e-16 - a probability below about 1e-10 becomes a staircase in the parameters and one below 1e-16 is 0, so
    % the optimizer stalls on observations that the distribution fits badly. There the probability is taken from
    % the upper-tail probabilities S = 1 - F, computed directly: S(l) - S(u).
    Up = ~Exact & Fl > 0.5;
    if any(Up)
        dp(Up) = DistCDF(dist,l(Up),bDist(Up,:),'upper') - DistCDF(dist,u(Up),bDist(Up,:),'upper');
    end
    Dens = Exact & ~Zero0;
    if any(Dens)
        dp(Dens) = DistPDF(dist,u(Dens),bDist(Dens,:));
    end
    if Censor0
        dp(Zero0) = F0; % P(WTP* <= 0) = F(0)
    else
        dp(Zero0) = 0; % zeros only from the spike
    end
    Hit0 = (~Exact & (l <= 0) & (u > 0)) | (Exact & (u == 0)); % 0 in [l, u), or an exact zero
end

p = (1-pSpike).*dp + pSpike.*Hit0; % scale down to allow for the probability of spike; add it where 0 is in the interval

if RealMin == 0
    p(p < 0) = 0; % rounding of a probability of 0, or a density at parameters outside the parameter space: log(0) = -Inf, not a complex number
    f = log(p).*weights;
else
    p(p > 1 & ~Dens) = 1; % probabilities (not densities) capped at 1
    f = log(max(p,eps)).*weights;
% f = log(max(p,realmin)).*weights;
end

end


function F = DistCDF(dist,x,P,tail)
% CDF of the latent WTP at x (n x 1) for parameters P (n x numDistParam); with tail = 'upper' the upper-tail
% probability 1 - F, computed directly (accurate where F is close to 1)
if nargin < 4
    tail = {};
else
    tail = {tail};
end
switch dist
    case 0 % Normal % mu, sigma>0
        F = cdf('Normal',x,P(:,1),P(:,2),tail{:});
    case 1 % Logistic % mu, sigma>0
        F = cdf('Logistic',x,P(:,1),P(:,2),tail{:});
    case 2 % Extreme Value % mu, sigma>0
        F = cdf('Extreme Value',x,P(:,1),P(:,2),tail{:});
    case 3 % Generalized Extreme Value % k, sigma>0, mu
        F = cdf('Generalized Extreme Value',x,P(:,1),P(:,2),P(:,3),tail{:});
    case 4 % tLocationScale % mu, sigma>0, nu>0
        F = cdf('tLocationScale',x,P(:,1),P(:,2),P(:,3),tail{:});
    case 5 % Uniform % min, max
        F = cdf('Uniform',x,P(:,1),P(:,2),tail{:});
    case 6 % Johnson SU % gamma, delta>0, xi, lambda>0
        F = JohnsonCDF(x,P(:,1),P(:,2),P(:,3),P(:,4),'SU',tail{:});
    case 10 % Exponential % mu>0
        F = cdf('Exponential',x,P(:,1),tail{:});
    case 11 % Lognormal % mu, sigma>0
        F = cdf('Lognormal',x,P(:,1),P(:,2),tail{:});
    case 12 % Loglogistic % mu>0, sigma>0
        F = cdf('Loglogistic',x,P(:,1),P(:,2),tail{:});
    case 13 % Weibull % A>0, B>0
        F = cdf('Weibull',x,P(:,1),P(:,2),tail{:});
    case 14 % Rayleigh % B>0
        F = cdf('Rayleigh',x,P(:,1),tail{:});
    case 15 % Gamma % a>0, b>0
        F = cdf('Gamma',x,P(:,1),P(:,2),tail{:});
    case 16 % BirnbaumSaunders % beta>0, gamma>0
        F = cdf('BirnbaumSaunders',x,P(:,1),P(:,2),tail{:});
    case 17 % Generalized Pareto % k, sigma>0, theta
        F = cdf('Generalized Pareto',x,P(:,1),P(:,2),P(:,3),tail{:});
    case 18 % InverseGaussian % mu>0, lambda>0 (cdf('InverseGaussian',...) does not accept vectors of parameters)
        F = InvGaussCDF(x,P(:,1),P(:,2),tail{:});
    case 19 % Nakagami % mu>=0.5, omega>0
        F = cdf('Nakagami',x,P(:,1),P(:,2),tail{:});
    case 20 % Rician % s>=0, sigma>0
        F = cdf('Rician',x,P(:,1),P(:,2),tail{:});
    case 21 % Johnson SB % gamma, delta>0, xi, lambda>0
        F = JohnsonCDF(x,P(:,1),P(:,2),P(:,3),P(:,4),'SB',tail{:});
    case 22 % Johnson SL % gamma, delta>0, xi, lambda>0
        F = JohnsonCDF(x,P(:,1),P(:,2),P(:,3),P(:,4),'SL',tail{:});
    case 23 % Truncated normal (truncated to [0, Inf)) % mu, sigma>0
        F = TruncNormCDF(x,P(:,1),P(:,2),0,Inf,tail{:});
    case 31 % Poisson % lambda>0
        F = cdf('Poisson',x,P(:,1),tail{:});
    case 32 % Negative Binomial % R>0, 0<P<1
        F = NegBinCDF(x,P(:,1),P(:,2),tail{:}); % (cdf('Negative Binomial',...) is slow for vectors of parameters)
end
F = F(:);
end


function d = DistPDF(dist,x,P)
% density (pmf for discrete distributions) of the latent WTP at x (n x 1) for parameters P (n x numDistParam)
switch dist
    case 0
        d = pdf('Normal',x,P(:,1),P(:,2));
    case 1
        d = pdf('Logistic',x,P(:,1),P(:,2));
    case 2
        d = pdf('Extreme Value',x,P(:,1),P(:,2));
    case 3
        d = pdf('Generalized Extreme Value',x,P(:,1),P(:,2),P(:,3));
    case 4
        d = pdf('tLocationScale',x,P(:,1),P(:,2),P(:,3));
    case 5
        d = pdf('Uniform',x,P(:,1),P(:,2));
    case 6
        d = JohnsonPDF(x,P(:,1),P(:,2),P(:,3),P(:,4),'SU');
    case 10
        d = pdf('Exponential',x,P(:,1));
    case 11
        d = pdf('Lognormal',x,P(:,1),P(:,2));
    case 12
        d = pdf('Loglogistic',x,P(:,1),P(:,2));
    case 13
        d = pdf('Weibull',x,P(:,1),P(:,2));
    case 14
        d = pdf('Rayleigh',x,P(:,1));
    case 15
        d = pdf('Gamma',x,P(:,1),P(:,2));
    case 16
        d = pdf('BirnbaumSaunders',x,P(:,1),P(:,2));
    case 17
        d = pdf('Generalized Pareto',x,P(:,1),P(:,2),P(:,3));
    case 18
        d = InvGaussPDF(x,P(:,1),P(:,2));
    case 19
        d = pdf('Nakagami',x,P(:,1),P(:,2));
    case 20
        d = pdf('Rician',x,P(:,1),P(:,2));
    case 21
        d = JohnsonPDF(x,P(:,1),P(:,2),P(:,3),P(:,4),'SB');
    case 22
        d = JohnsonPDF(x,P(:,1),P(:,2),P(:,3),P(:,4),'SL');
    case 23
        d = TruncNormPDF(x,P(:,1),P(:,2),0,Inf);
    case 31
        d = pdf('Poisson',x,P(:,1));
    case 32
        d = pdf('Negative Binomial',x,P(:,1),P(:,2));
end
d = d(:);
end


function F = NegBinCDF(x,R,P,tail)
% CDF of the negative binomial distribution, elementwise: the incomplete beta function I_P(R,floor(x)+1); with tail = 'upper' 1 - CDF.
% The values of MATLAB's nbincdf (to 1e-12), which uses the same function for the upper tail only: for the lower tail and vectors of
% parameters it adds up a table of max(x) by n probabilities, so that with upper bounds in the thousands (incomes) one evaluation of
% the likelihood took seconds.
x = floor(x(:)); R = R(:).*ones(size(x)); P = P(:).*ones(size(x));
Upper = nargin > 3 && strcmp(tail,'upper');
F = double(repmat(Upper,size(x))); % x < 0
F(x == Inf) = ~Upper;
Valid = R > 0 & isfinite(R) & P > 0 & P <= 1;
I = Valid & x >= 0 & isfinite(x);
if Upper
    F(I) = betainc(P(I),R(I),x(I)+1,'upper');
else
    F(I) = betainc(P(I),R(I),x(I)+1);
end
F(~Valid) = NaN; % invalid parameters (as MATLAB's cdf)
end


function F = InvGaussCDF(x,mu,lambda,tail)
% CDF of the inverse Gaussian distribution (MATLAB parameterisation: mean mu, shape lambda), elementwise:
% Phi(sqrt(lambda/x)*(x/mu - 1)) + exp(2*lambda/mu)*Phi(-sqrt(lambda/x)*(x/mu + 1)), the second term in logs;
% with tail = 'upper' 1 - CDF: Phi(-sqrt(lambda/x)*(x/mu - 1)) - exp(2*lambda/mu)*Phi(-sqrt(lambda/x)*(x/mu + 1))
x = x(:); mu = mu(:).*ones(size(x)); lambda = lambda(:).*ones(size(x));
F = zeros(size(x));
I = x > 0 & isfinite(x) & mu > 0 & lambda > 0;
r = sqrt(lambda(I)./x(I));
t2 = r.*(x(I)./mu(I) + 1); % >= 0
logPhiNeg = log(0.5*erfcx(t2/sqrt(2))) - t2.^2/2; % log(Phi(-t2)), accurate for large t2
if nargin > 3 && strcmp(tail,'upper')
    F(x <= 0) = 1;
    F(I) = normcdf(-r.*(x(I)./mu(I) - 1)) - exp(2*lambda(I)./mu(I) + logPhiNeg);
else
    F(I) = normcdf(r.*(x(I)./mu(I) - 1)) + exp(2*lambda(I)./mu(I) + logPhiNeg);
    F(x == Inf) = 1;
end
F = min(max(F,0),1);
F(~(mu > 0 & lambda > 0)) = NaN; % invalid parameters (as MATLAB's cdf)
end


function d = InvGaussPDF(x,mu,lambda)
% density of the inverse Gaussian distribution (mean mu, shape lambda), elementwise
x = x(:); mu = mu(:).*ones(size(x)); lambda = lambda(:).*ones(size(x));
d = zeros(size(x));
I = x > 0 & isfinite(x);
d(I) = sqrt(lambda(I)./(2*pi*x(I).^3)).*exp(-lambda(I).*(x(I)-mu(I)).^2./(2*mu(I).^2.*x(I)));
d(~(mu > 0 & lambda > 0)) = NaN; % invalid parameters (as MATLAB's pdf)
end

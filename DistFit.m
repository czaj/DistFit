function Results = DistFit(INPUT,varargin)
% DistFit fits a parametric distribution of willingness to pay (WTP) by maximum likelihood to interval
% responses (payment card, dichotomous choice), exact responses (open-ended questions) or a mix of them.
%
%   Results = DistFit(INPUT)             normal distribution
%   Results = DistFit(INPUT, dist)       distribution with the code dist
%   Results = DistFit(INPUT, dist, b0)   with starting values b0 (full parameter vector): one run of the optimizer from them
%
% INPUT - structure with the data and the options (only bounds is required; [] means the default):
%   bounds     n x 2 matrix [l u]: l < u is the interval [l, u) (l is paid, u is not), l == u an exact value;
%              -Inf and Inf are allowed (open intervals); [0 0] is WTP = 0
%   X          n x K covariates of every distribution parameter (and of the spike); rows with NaN are skipped
%   NamesX     names of the covariates (cell array of character vectors, or string array)
%   WT         n x 1 weights of the observations (rescaled to mean 1)
%   Spike      1 - zero inflation: WTP = 0 with probability Phi(b_spike + X*b_spike_X); 2 - the same as
%              Censor0 = 1 (default 0)
%   Censor0    1 - censoring at 0: observed WTP = max(WTP*,0); dist 0-6 only (default 0)
%   BActive    0/1 for every parameter: 0 keeps it at its starting value (default all 1; Johnson SL: lambda fixed)
%   ExpB       0/1 for every parameter: 1 - the parameter enters the model as exp(b) (default all 0)
%   HessEstFix covariance matrix of the estimates: 3 - inverse of the observed Hessian (default), 2 - BHHH with
%              the Jacobian from jacobianest, 1 - BHHH with a finite-difference Jacobian, 0 - retained from fmincon
%   SimStats   1 - simulate the mean, s.d., median and quantiles of the fitted distribution (default 0)
%   RealMin    1 - probabilities floored at eps before taking logs (default), 0 - no floor
%   Algorithm  'interior-point' (default; 'sqp' for Johnson SB and SL), 'sqp', 'active-set', or 'search' (fminsearch)
%   MaxIter    maximum number of iterations (default 1000, with 10 x MaxIter function evaluations)
%   OptimOpt   fmincon options, replacing the defaults
%
% dist - 0 normal (default), 1 logistic, 2 extreme value, 3 generalized extreme value, 4 t location-scale,
%   5 uniform, 6 Johnson SU, 10 exponential, 11 lognormal, 12 log-logistic, 13 Weibull, 14 Rayleigh, 15 gamma,
%   16 Birnbaum-Saunders, 17 generalized Pareto, 18 inverse Gaussian, 19 Nakagami, 20 Rician, 21 Johnson SB,
%   22 Johnson SL, 23 normal truncated at 0, 31 Poisson, 32 negative binomial
%
% Results - structure with beta, std, pv, stars (estimates, standard errors, p-values, *** p < 0.01,
%   ** p < 0.05, * p < 0.10), fval (log-likelihood), AIC, AICc, BIC (divided by n), ModelDiagnostics, hess,
%   ihess, HessEstFix (the method actually used), flag and out (of fmincon or fminsearch), b0, BActive, Spike,
%   Censor0, R_out (the results table as a cell array; xlsResults saves it) and, with SimStats = 1, stats and
%   stats_out.
%
% The parameter vector is ordered: distribution parameters, spike, covariates of the first, ..., of the last
% distribution parameter, covariates of the spike. README.md has the likelihood of each kind of observation, the
% parameters of each distribution and examples; demo.m is a complete run.


%% check no. of inputs
cprintf('\n\n')
if nargin < 1
    error('Too few input arguments for DistFit(INPUT,dist,b0)')
elseif nargin > 3
    error('Too many input arguments for DistFit(INPUT,dist,b0)')
elseif nargin == 1
    dist = [];
    b0 = [];
elseif nargin == 2
    dist = varargin{1};
    b0 = [];
elseif nargin == 3
    dist = varargin{1};
    b0 = varargin{2};
end

% save DistFit_tmp
% return

%% distribution type:

if ~exist('dist','var') || isempty(dist)
    disp('Assuming normally distributed Results')
    dist = 0;
elseif ~any(dist == [0:6,10:23,31:32])
    error('Unsupported distribution type')
end

% Mass at 0 - two independent switches:
% INPUT.Spike = 1   - zero inflation: with probability p (probit, with covariates if X is given) WTP = 0
% INPUT.Censor0 = 1 - censoring at 0: observed WTP = max(WTP*,0), so P(WTP = 0) includes F(0) (Kristrom 1997, Tobit);
%                     distributions defined on the whole real line only (dist = 0-6)
% INPUT.Spike = 2   - shorthand for INPUT.Spike = 0 with INPUT.Censor0 = 1
if ~isfield(INPUT,'Spike') || isempty(INPUT.Spike)
    INPUT.Spike = false;
end
if ~isfield(INPUT,'Censor0') || isempty(INPUT.Censor0)
    Censor0Given = false;
    INPUT.Censor0 = false;
else
    Censor0Given = true;
end
if ~isscalar(INPUT.Spike) || ~any(double(INPUT.Spike) == [0,1,2])
    error('INPUT.Spike must be 0 (no spike), 1 (zero inflation) or 2 (censoring at 0, same as INPUT.Censor0 = 1)')
end
if ~isscalar(INPUT.Censor0) || ~any(double(INPUT.Censor0) == [0,1])
    error('INPUT.Censor0 must be 0 or 1')
end
if double(INPUT.Spike) == 2
    if Censor0Given && double(INPUT.Censor0) == 0
        error('INPUT.Spike = 2 means censoring at 0 without zero inflation - it cannot be combined with INPUT.Censor0 = 0')
    end
    INPUT.Spike = false;
    INPUT.Censor0 = true;
else
    INPUT.Spike = (double(INPUT.Spike) == 1);
    INPUT.Censor0 = (double(INPUT.Censor0) == 1);
end
if INPUT.Censor0 && ~any(dist == 0:6)
    error('Censoring at 0 (INPUT.Censor0 = 1 or INPUT.Spike = 2) requires a distribution defined on the whole real line (dist = 0-6)')
end
if ~isfield(INPUT,'SimStats') || isempty(INPUT.SimStats)
    INPUT.SimStats = false;
end
if ~islogical(INPUT.SimStats)
    if any(INPUT.SimStats == [0,1])
        INPUT.SimStats = (INPUT.SimStats==1);
    else
        error('INPUT.SimStats value not logical')
    end
end
if ~isfield(INPUT,'HessEstFix') || isempty(INPUT.HessEstFix)
    INPUT.HessEstFix = 3;
elseif all(INPUT.HessEstFix ~= 0:3)
    error('Incorrect INPUT.HessEstFix setting - available options are: 0 - retained from optimization, 1 - BHHH (finite-difference Jacobian), 2 - BHHH (high-precision numerical Jacobian), 3 - observed Hessian (numerical)')
end
if ~isfield(INPUT,'RealMin') || isempty(INPUT.RealMin) || ~any([0,1] == INPUT.RealMin)
    INPUT.RealMin = 1;
end

%% check INPUT

% data of an integer class, single or logical (counts read as int32, dummy variables) are used as double
for Field_tmp = {'bounds','X','WT'}
    if isfield(INPUT,Field_tmp{1}) && (isnumeric(INPUT.(Field_tmp{1})) || islogical(INPUT.(Field_tmp{1}))) && ~isa(INPUT.(Field_tmp{1}),'double')
        INPUT.(Field_tmp{1}) = double(INPUT.(Field_tmp{1}));
    end
end

if size(INPUT.bounds,2) < 2
    error('Providing lower and upper bounds for Results required')
elseif any(isnan(INPUT.bounds(:)))
    error('Some of the lower or upper bounds for Results missing (NaN)')
elseif any(sum(isfinite(INPUT.bounds),2)==0) % both bounds infinite
    error('Dataset includes observations with infinite bounds')
elseif any(INPUT.bounds(:,1) > INPUT.bounds(:,2))
    error('Some lower bounds are greater than upper bounds')
    % elseif any(dist == [10:21,31:32]) && any(INPUT.bounds(:,2) < 0)
    %     error('Negative upper bounds not consistent with the distribution type')
    % elseif any(dist == [10:20,31:32]) && any(INPUT.bounds(:,1) < 0)
    %     cprintf(rgb('DarkOrange'), 'WARNING: Negative lower bounds not consistent with the distribution type - censoring to 0 \n')
    %     INPUT.bounds(INPUT.bounds(:,1)<0,1) = 0;
    %     INPUT.bounds(:,2) = max(INPUT.bounds,[],2);
    % elseif dist == 5 && any(INPUT.bounds(:,1) == -Inf)
    %     cprintf(rgb('DarkOrange'), 'WARNING: -Inf lower bounds not consistent with uniform distribution - censoring to minimum finite bound \n')
    %     INPUT.bounds(INPUT.bounds(:,1)==-Inf,1) = min([INPUT.bounds(isfinite(INPUT.bounds));0]);
    %     INPUT.bounds(:,2) = max(INPUT.bounds,[],2);
end

% intervals are [l, u): l is paid, u is not; l == u is an exact value; [0 0] is WTP = 0
Exact_tmp = INPUT.bounds(:,1) == INPUT.bounds(:,2);
if INPUT.Censor0 && any((Exact_tmp & INPUT.bounds(:,2) < 0) | (~Exact_tmp & INPUT.bounds(:,2) <= 0))
    error('With censoring at 0 (INPUT.Censor0 = 1 or INPUT.Spike = 2) WTP cannot be negative - some observations are below 0 (exact values < 0 or intervals [l, u) with u <= 0)')
end
if (INPUT.Spike || INPUT.Censor0) && ~any((Exact_tmp & INPUT.bounds(:,2) == 0) | (~Exact_tmp & INPUT.bounds(:,1) <= 0 & INPUT.bounds(:,2) > 0))
    cprintf(rgb('DarkOrange'), 'WARNING: The model has a mass at 0 (Spike or Censor0), but no observation includes WTP = 0 - code zeros as [0 0], or as intervals [l, u) with l <= 0 < u \n')
end

% distributions on positive values only (the generalized Pareto and Johnson SB / SL have a location parameter, so their
% support can include negative values); for the discrete ones an exact zero [0 0] is a valid count
if any(dist == [10:16,18:20,23]) && (~INPUT.Spike && any(INPUT.bounds(:,2) <= 0) || (INPUT.Spike && any(INPUT.bounds(:,2) < 0)))
    cprintf(rgb('DarkOrange'), 'WARNING: Data contains observations not consistent with the distribution type (upper bound = zero or negative) \n')
elseif any(dist == [31,32]) && any(INPUT.bounds(:,2) < 0 | (~Exact_tmp & INPUT.bounds(:,2) <= 0))
    cprintf(rgb('DarkOrange'), 'WARNING: Data contains observations not consistent with the distribution type (upper bound = zero or negative) \n')
end

if any(dist == [31,32]) && any(INPUT.bounds(isfinite(INPUT.bounds)) ~= round(INPUT.bounds(isfinite(INPUT.bounds))))
    cprintf(rgb('DarkOrange'), 'WARNING: Non-integer bounds with a discrete distribution - [l, u) is read as the integers from ceil(l) to ceil(u)-1 \n')
end

% if any(dist == [31:32]) && ~isinteger(INPUT.bounds(isfinite(INPUT.bounds))) % also 32?
% %     cprintf(rgb('DarkOrange'), 'WARNING: Rounding up finite bounds to integer values to match the distribution type \n')
% %     INPUT.bounds(isfinite(INPUT.bounds)) = round(INPUT.bounds(isfinite(INPUT.bounds)));
%     cprintf(rgb('DarkOrange'), 'WARNING: Data contains observations not consistent with the distribution type (not integer)\n')
% end

% if any(dist == 11:20) && any(INPUT.bounds(:,2) == 0)
%     cprintf(rgb('DarkOrange'), 'WARNING: 0 upper bounds not consistent with lognormal distribution - censoring to eps \n')
%     INPUT.bounds(INPUT.bounds(:,2)==0,2) = eps;
% end
% if any(dist == [21:22]) && any(INPUT.bounds(:,1) == -Inf)
%     cprintf(rgb('DarkOrange'), 'WARNING: -Inf lower bounds not consistent with Johnson SB / SL distribution - censoring to minimum finite bound or 0 \n')
%     INPUT.bounds(INPUT.bounds(:,1)==-Inf,1) = min([INPUT.bounds(isfinite(INPUT.bounds));0]);
%     INPUT.bounds(:,2) = max(INPUT.bounds,[],2);
% end
% Uniform and Johnson SB: observations with upper bound Inf (WTP > l) are kept - the support only has to reach above l


% this is temporary:
% if dist == 21 && any(INPUT.bounds(:) == 0)
% cprintf(rgb('DarkOrange'), 'WARNING: Bounds = 0 not consistent with the distribution type - censoring to eps \n')
% INPUT.bounds(INPUT.bounds==0) = eps;
% end
% if dist == 21 && any(isinf(INPUT.bounds(:)))
% cprintf(rgb('DarkOrange'), 'WARNING: Bounds = Inf not consistent with the distribution type - censoring to max bound\n')
% INPUT.bounds(isinf(INPUT.bounds)) = max(INPUT.bounds(~isinf(INPUT.bounds(:,2)),2));
% end

if ~isfield(INPUT,'WT') || isempty(INPUT.WT)
    INPUT.WT = ones(size(INPUT.bounds,1),1);
elseif (size(INPUT.WT,1) ~= size(INPUT.bounds,1))
    error('Number of weights not consistent with the number of observations')
elseif size(INPUT.WT,2) ~= 1
    error('Matrix of weights is not a single column vector')
else
    disp('Observations are weighted')
end

if ~isfield(INPUT,'X') || isempty(INPUT.X)
    INPUT.X = zeros(size(INPUT.bounds,1),0);
elseif size(INPUT.X,1) ~= size(INPUT.bounds,1)
    error('Inconsistent size of bounds and explanatory variables (X)')
else
    NaN_index = sum(isnan(INPUT.X),2) > 0;
    if sum(NaN_index)>0
        cprintf(rgb('DarkOrange'), 'WARNING: Skipping ')
        cprintf(['*',num2str(rgb('DarkOrange'))], [num2str(sum(NaN_index)),' '])
        cprintf(rgb('DarkOrange'), 'out of ')
        cprintf(['*',num2str(rgb('DarkOrange'))], [num2str(size(NaN_index,1)),' '])
        cprintf(rgb('DarkOrange'), 'observatons with missing values of the explanatory variables \n')
        INPUT.bounds = INPUT.bounds(~NaN_index,:);
        INPUT.X = INPUT.X(~NaN_index,:);
        INPUT.WT = INPUT.WT(~NaN_index,:);
    end
    if isfield(INPUT,'NamesX') && (ischar(INPUT.NamesX) || isstring(INPUT.NamesX))
        INPUT.NamesX = cellstr(INPUT.NamesX); % a name or a string array: the results table needs a cell array of character vectors
    end
    if isfield(INPUT,'NamesX') == 0 || isempty(INPUT.NamesX) || length(INPUT.NamesX) ~= size(INPUT.X,2)
        INPUT.NamesX = (1:size(INPUT.X,2))';
        INPUT.NamesX = cellstr(num2str(INPUT.NamesX));
        % INPUT.NamesX = num2cell(INPUT.NamesX);
    else
        INPUT.NamesX = INPUT.NamesX(:);
    end
end

if sum(INPUT.WT) ~= size(INPUT.bounds,1)
    cprintf(rgb('DarkOrange'), 'WARNING: Scaling weights for unit mean \n')
%     INPUT.WT = INPUT.WT - mean(INPUT.WT) + 1;
    INPUT.WT = INPUT.WT.*size(INPUT.WT,1)./sum(INPUT.WT);
end

numDistParam = 1*any(dist == [10,14,31]) + 2*any(dist == [0:2,5,11:13,15,16,18:20,23,32]) + 3*any(dist == [3,4,17]) + 4*any(dist == [6,21:22]);

numX = size(INPUT.X,2);
numB = (numDistParam + INPUT.Spike) * (1 + numX);

if ~isfield(INPUT,'BActive') || isempty(INPUT.BActive) % 1 - parameter estimated, 0 - parameter fixed at its starting value (b0)
    INPUT.BActive = true(numB,1);
    if dist == 22 % Johnson SL: gamma and lambda enter only through gamma - delta*log(lambda) - lambda (and its covariates) fixed at the starting value (1)
        INPUT.BActive(4) = false;
        INPUT.BActive(numDistParam+INPUT.Spike+3*numX+1:numDistParam+INPUT.Spike+4*numX) = false;
    end
elseif numel(INPUT.BActive) ~= numB
    error(['Length of INPUT.BActive (',num2str(numel(INPUT.BActive)),') not consistent with the number of model parameters (',num2str(numB),')'])
else
    INPUT.BActive = INPUT.BActive(:) ~= 0;
    if dist == 22 && INPUT.BActive(4)
        cprintf(rgb('DarkOrange'), 'WARNING: Johnson SL parameters gamma and lambda are not separately identified - consider fixing lambda (INPUT.BActive(4) = 0) \n')
    end
end
numBActive = sum(INPUT.BActive);


%% starting values:


if exist('b0','var') && ~isempty(b0)
    b0 = b0(:);
    if size(b0,1) ~= numB
        cprintf(rgb('DarkOrange'), 'WARNING: Incorrect number of starting values - using midpoint-based estimates as starting values \n')
        b0 = [];
    end
end

if INPUT.Spike
    % starting values: the distribution is fitted to observations other than exact zeros [0 0];
    % the spike starts at the share of these zeros (at least 0.1)
    Zero_tmp = INPUT.bounds(:,1) == 0 & INPUT.bounds(:,2) == 0;
    bounds_tmp = INPUT.bounds(~Zero_tmp,:);
    pSpike = min(norminv(max(mean(Zero_tmp),0.1),0,1),7); % within the bounds of the spike index (+-8)
else
    bounds_tmp = INPUT.bounds;
    pSpike = [];
end
boundsSup_tmp = bounds_tmp; % observations that the support must contain (uniform, Johnson SB and SL): not the zeros of the spike
if INPUT.Censor0
    boundsSup_tmp = INPUT.bounds;
end
midpoint = mean(bounds_tmp,2);
midpoint(~isfinite(midpoint)) = bounds_tmp(~isfinite(midpoint),2);
midpoint(~isfinite(midpoint)) = bounds_tmp(~isfinite(midpoint),1);

% Units of WTP: fmincon starts from a unit Hessian and stops when a step is below 1e-12 of the parameters. The derivatives with
% respect to the parameters that have the units of WTP (mu, sigma ...; omega of the Nakagami distribution: their square) are
% inversely proportional to these units, so with WTP in thousands or millions the optimizer hardly moved them and stopped near
% the starting values. With the default options it works with these parameters (and the constraints) divided by a power of 10
% that brings the s.d. of the midpoints to about 10, if it is not between 1 and 100. The starting values are computed in these
% units too. The results are reported in the units of the data.
Unit_tmp = 1;
if std(midpoint) > 100 || (std(midpoint) > 0 && std(midpoint) < 1)
    Unit_tmp = 10^round(log10(std(midpoint)/10));
end
switch dist % power of the units of WTP in each distribution parameter
    case {11,12,32} % Lognormal, Loglogistic (parameters of log(WTP)), Negative Binomial
        Dim_tmp = zeros(1,numDistParam);
    case {3,17} % Generalized Extreme Value, Generalized Pareto
        Dim_tmp = [0 1 1];
    case 4 % tLocationScale
        Dim_tmp = [1 1 0];
    case {6,21,22} % Johnson
        Dim_tmp = [0 0 1 1];
    case {13,16} % Weibull, BirnbaumSaunders
        Dim_tmp = [1 0];
    case 15 % Gamma
        Dim_tmp = [0 1];
    case 19 % Nakagami
        Dim_tmp = [0 2];
    otherwise
        Dim_tmp = ones(1,numDistParam);
end

b0Auto = ~exist('b0','var') || isempty(b0); % starting values computed below (not given by the user)
if ~exist('b0','var') || isempty(b0)
    OptimOptFit = statset('gevfit');
    OptimOptFit.MaxFunEvals = 1e6;
    OptimOptFit.MaxIter = 1e3;
    warnState = warning; restoreWarn = onCleanup(@() warning(warnState)); %#ok<NASGU> % the state of the warnings is put back when the function ends
    warning('off','stats:gevfit:ConvergedToBoundary')
    warning('off','stats:mlecov:NonPosDefHessian')
    % OptimOptFit.Display = 'iter';
    
    FitUnit_tmp = 1;
    if any(dist == [0:4,6,10,13:20,23]) % distributions fitted to the midpoints in the units of Unit_tmp
        FitUnit_tmp = Unit_tmp;
        midpoint = midpoint/Unit_tmp;
    end
    
    switch dist
        
        % unbounded
        case 0 % normal
            pd = fitdist(midpoint,'Normal','Options',OptimOptFit);
            b0 = pd.ParameterValues; % mu, sigma
        case 1 % logistic
            pd = fitdist(midpoint,'Logistic','Options',OptimOptFit);
            b0 = pd.ParameterValues; % mu, sigma
        case 2 % Extreme Value
            pd = fitdist(midpoint,'ExtremeValue','Options',OptimOptFit);
            b0 = pd.ParameterValues; % mu sigma
        case 3 % Generalized Extreme Value
            pd = fitdist(midpoint,'GeneralizedExtremeValue','Options',OptimOptFit);
            b0 = pd.ParameterValues; % k, sigma, mu
        case 4 % tLocationScale
            pd = fitdist(midpoint,'tLocationScale','Options',OptimOptFit);
            b0 = pd.ParameterValues; % mu, sigma, nu
            b0(3) = min(b0(3),10); % the midpoints of intervals have no tails (nu of 1e6), and from there, where the likelihood is flat in nu, the optimizer does not return
        case 5 % uniform
            % support strictly containing all finite bounds: on its boundary the optimizer cannot move
            Fin_tmp = boundsSup_tmp(isfinite(boundsSup_tmp));
            Range_tmp = max(max(Fin_tmp) - min(Fin_tmp),1);
            b0 = [min(Fin_tmp)-0.05*Range_tmp, max(Fin_tmp)+0.05*Range_tmp]; % min, max
        case 6 % Johnson SU
            % pd = f_johnson_fit(midpoint);
            % b0 = pd.coef;
            b0 = [0,1,mean(midpoint),std(midpoint)/1.78]; % gamma, delta, mi, sigma
            % stable
            
            % bounded (0,Inf)
        case 10 % exponential            
            pd = fitdist(midpoint(midpoint>0),'Exponential','Options',OptimOptFit);
            b0 = pd.ParameterValues; % mu
        case 11 % lognormal
            pd = fitdist(midpoint(midpoint>0),'Lognormal','Options',OptimOptFit);
            b0 = pd.ParameterValues; % mu, sigma
        case 12 % loglogistic
            pd = fitdist(midpoint(midpoint>0),'Loglogistic','Options',OptimOptFit);
            b0 = pd.ParameterValues; % mu, sigma
        case 13 % Weibull
            pd = fitdist(midpoint(midpoint>0),'Weibull','Options',OptimOptFit);
            b0 = pd.ParameterValues; % A, B
        case 14 % Rayleigh
            pd = fitdist(midpoint(midpoint>0),'Rayleigh','Options',OptimOptFit);
            b0 = pd.ParameterValues; % B
        case 15 % Gamma
            pd = fitdist(midpoint(midpoint>0),'Gamma','Options',OptimOptFit);
            b0 = pd.ParameterValues; % a, b
        case 16 % BirnbaumSaunders
            pd = fitdist(midpoint(midpoint>0),'BirnbaumSaunders','Options',OptimOptFit);
            b0 = pd.ParameterValues; % beta, gamma
        case 17 % Generalized Pareto
            pd = fitdist(midpoint(midpoint>0),'GeneralizedPareto','Options',OptimOptFit);
            b0 = pd.ParameterValues; % k, sigma, theta
        case 18 % InverseGaussian
            pd = fitdist(midpoint(midpoint>0),'InverseGaussian','Options',OptimOptFit);
            b0 = pd.ParameterValues; % mu, lambda
        case 19 % Nakagami
            pd = fitdist(midpoint(midpoint>0),'Nakagami','Options',OptimOptFit);
            b0 = pd.ParameterValues; % mu, omega
        case 20 % Rician
            pd = fitdist(midpoint(midpoint>0),'Rician','Options',OptimOptFit);
            b0 = pd.ParameterValues; % s, sigma
        case 21 % Johnson SB % gamma, delta, mi, sigma
            % b0 = [skewness(midpoint,0),kurtosis(midpoint,0),mean(midpoint),std(midpoint)];
            % pd = f_johnson_fit(midpoint);
            % b0 = pd.coef;
            % support (xi, xi+lambda) strictly containing all finite bounds
            Fin_tmp = boundsSup_tmp(isfinite(boundsSup_tmp));
            Range_tmp = max(max(Fin_tmp) - min(Fin_tmp),1);
            b0 = [0,1,min(Fin_tmp)-0.05*Range_tmp,1.1*Range_tmp]; % gamma, delta, xi, lambda
        case 22 % Johnson SL
            % support (xi, Inf) strictly containing all finite bounds; lambda = 1 (not identified jointly with gamma)
            Fin_tmp = boundsSup_tmp(isfinite(boundsSup_tmp));
            Range_tmp = max(max(Fin_tmp) - min(Fin_tmp),1);
            b0 = [1-2*log(Range_tmp),2,min(Fin_tmp)-0.05*Range_tmp,1]; % gamma, delta, xi, lambda
%             b0 = [0.5,0.5,0,50];
            % case x % Burr
            % pd = fitdist(midpoint,'Burr','Options',OptimOptFit); % Error - Parto distribution fits better
            % b0 = pd.ParameterValues; %
            % elseif dist==23 % generalized inverse Gaussian
            % % b0 =
            % elseif dist==24 % sinh-arcsinh
            % % b0 =
         case 23 % Truncated normal              
%             [norm_trunc, phat, phat_ci] = fitdist_ntrunc(midpoint,[0, Inf]);            
%             b0 = phat; % mu, sigma
            % this just uses normal for now:            
            pd = fitdist(midpoint,'Normal','Options',OptimOptFit);
            b0 = pd.ParameterValues; % mu, sigma
            
            % discrete
        case 31 % Poisson
            pd = fitdist(round(midpoint(midpoint>0)),'Poisson','Options',OptimOptFit);
            b0 = pd.ParameterValues; % lambda
        case 32 % negative binomial
            try
                pd = fitdist(round(midpoint(midpoint>0)),'NegativeBinomial','Options',OptimOptFit);
                b0 = pd.ParameterValues; % R, P
            catch % fitdist stops when the midpoints are not overdispersed (R = Inf); this says nothing about the data in the intervals
                b0 = [10, 10/(10 + mean(round(midpoint(midpoint>0))))]; % the same mean, R = 10
            end
    end
    
    b0 = b0.*FitUnit_tmp.^Dim_tmp;
    b0 = [b0 pSpike zeros(1,numX*(numDistParam + INPUT.Spike))];    
end

if isfield(INPUT,'ExpB') && ~isempty(INPUT.ExpB)
    if numel(INPUT.ExpB) ~= numel(b0) % a row or a column, whatever the orientation of b0
        cprintf(rgb('DarkOrange'), 'WARNING: Size of ExpB not consistent with the number of model parameters\n')
        INPUT.ExpB = false(size(b0));
    else
        INPUT.ExpB = INPUT.ExpB(:)==1;        
    end
else
    INPUT.ExpB = false(size(b0));
end
if b0Auto && any(INPUT.ExpB(:))
    % the starting values computed above are those of the distribution parameters; a parameter with ExpB = 1 enters
    % the model as exp(b), so it starts at the logarithm of that value
    Log_tmp = INPUT.ExpB(:)' & b0(:)' > 0;
    b0(Log_tmp) = log(b0(Log_tmp));
end


%% check optimizer options:
% if ~isfield(INPUT,'OptimOpt') || isempty(INPUT.OptimOpt)
%     INPUT.OptimOpt = optimoptions('fminunc');
%     INPUT.OptimOpt.Algorithm = 'quasi-newton';
%     INPUT.OptimOpt.MaxFunEvals = 1e6; % Maximum number of function evaluations allowed (1000)
%     INPUT.OptimOpt.MaxIter = 1e3; % Maximum number of iterations allowed (500)
%     INPUT.OptimOpt.GradObj = 'off';
%     INPUT.OptimOpt.FinDiffType = 'central'; % ('forward')
%     INPUT.OptimOpt.TolFun = 1e-12;
%     INPUT.OptimOpt.TolX = 1e-12;
%     INPUT.OptimOpt.OutputFcn = @outputf;
%     % OptimOpt.Display = 'iter-detailed';
% end

if ~isfield(INPUT,'Algorithm') || isempty(INPUT.Algorithm) || ~ischar(INPUT.Algorithm) || ~ismember(INPUT.Algorithm,{'interior-point','sqp','active-set','trust-region-reflective','search'})
    if isfield(INPUT,'Algorithm') && ~isempty(INPUT.Algorithm)
        cprintf(rgb('DarkOrange'), 'WARNING: Unknown INPUT.Algorithm - using the default \n')
    end
    if any(dist == [21,22])
        INPUT.Algorithm = 'sqp';%'interior-point'; %'sqp'; 'active-set'; 'trust-region-reflective';
    else
        INPUT.Algorithm = 'interior-point'; %'sqp'; 'active-set'; 'trust-region-reflective';
    end
end

if isequal(INPUT.Algorithm,'search') % fminsearch options (also when INPUT.OptimOpt is given)
    options_tmp = optimset('MaxFunEvals',1e5,'MaxIter',1e4,'TolFun',1e-12,'TolX',1e-12,'OutputFcn',@outputf);
    if isfield(INPUT,'MaxIter') && ~isempty(INPUT.MaxIter)
        options_tmp.MaxIter = INPUT.MaxIter;
    end
end

OptimOptDefault = ~isfield(INPUT,'OptimOpt') || isempty(INPUT.OptimOpt); % options set here (not given by the user)
if ~isfield(INPUT,'OptimOpt') || isempty(INPUT.OptimOpt)
    INPUT.OptimOpt = optimoptions('fmincon');
    if ~isequal(INPUT.Algorithm,'search')
        INPUT.OptimOpt.Algorithm = INPUT.Algorithm;
    elseif any(dist == [21,22])
        INPUT.OptimOpt.Algorithm = 'sqp';
    else
        INPUT.OptimOpt.Algorithm = 'interior-point';
    end
    if isfield(INPUT,'MaxIter') && ~isempty(INPUT.MaxIter)
        INPUT.OptimOpt.MaxIter = INPUT.MaxIter;
    else
        INPUT.OptimOpt.MaxIter = 1e3; % Maximum number of iterations allowed (500)
    end
    INPUT.OptimOpt.MaxFunEvals = INPUT.OptimOpt.MaxIter*10; %1e12; % Maximum number of function evaluations allowed (1000)
    INPUT.OptimOpt.GradObj = 'off';
    INPUT.OptimOpt.FinDiffType = 'central'; % ('forward')
    INPUT.OptimOpt.TolFun = 1e-12;
    INPUT.OptimOpt.TolX = 1e-12;
    INPUT.OptimOpt.OutputFcn = @outputf;
    % OptimOpt.Display = 'iter-detailed';
end


%% Print model specification


Distributions = {...
    0 'Normal'; ...
    1 'Logistic'; ...
    2 'Extreme_Value'; ...
    3 'Generalized_Extreme_Value'; ...
    4 'tLocationScale'; ...
    5 'Uniform'; ...
    6 'Johnson_SU'; ...
    
    10 'Exponential'; ...
    11 'Lognormal'; ...
    12 'Loglogistic'; ...
    13 'Weibull'; ...
    14 'Rayleigh'; ...
    15 'Gamma'; ...
    16 'BirnbaumSaunders'; ...
    17 'Generalized_Pareto'; ...
    18 'Inverse_Gaussian'; ...
    19 'Nakagami'; ...
    20 'Rician'; ...
    21 'Johnson_SB'; ...
    22 'Johnson_SL'; ...
    23 'Truncated_Normal'; ...

    31 'Poisson'; ...
    32 'Negative_Binomial'};

cprintf('Fitting ')
cprintf('*blue',[Distributions{[Distributions{:,1}]==dist,2},' '])
cprintf('distribution')
Spec_tmp = {};
if INPUT.Spike
    Spec_tmp{end+1} = 'spike at 0 (zero inflation)';
end
if INPUT.Censor0
    Spec_tmp{end+1} = 'censoring at 0 (observed WTP = max(WTP*,0))';
end
if numX > 0
    Spec_tmp{end+1} = [num2str(numX),' covariate(s) of distribution parameters'];
end
if isempty(Spec_tmp)
    cprintf('.\n\n')
else
    cprintf(' with ')
    cprintf('*blue',strjoin(Spec_tmp,', '))
    cprintf('.\n\n')
end
if numBActive < numB
    cprintf(['Parameters fixed at their starting values (INPUT.BActive = 0): ',num2str(numB-numBActive),' out of ',num2str(numB),'.\n\n'])
end



%% Specify constraints

% Constraints are linear in the distribution parameters of each observation, theta_i = b_const + X_i*b_cov:
% A*b <= C, with the columns of A ordered as b (distribution parameters, spike, covariates of each distribution
% parameter, covariates of the spike). Support constraints refer to the lower bound of each observation; for an
% observation with lower bound -Inf (left-open interval) the upper bound is used instead, i.e. the support only has
% to start below it.
LBc = INPUT.bounds(:,1);
LBc(LBc == -Inf) = INPUT.bounds(LBc == -Inf,2);
UBc = INPUT.bounds(:,2); % likewise, for an observation with upper bound Inf the support only has to end above the lower bound
UBc(UBc == Inf) = INPUT.bounds(UBc == Inf,1);
if INPUT.Spike && ~INPUT.Censor0 % an exact zero [0 0] comes from the spike only: the support need not contain it
    LBc(Zero_tmp) = Inf; % constraints that can never bind are dropped below
    UBc(Zero_tmp) = -Inf;
end

switch dist
    
    % unbounded
%     case {0,1,2,11} % Normal: mu, sigma>=0; Logistic: mu, sigma>=0; % Extreme Value: mu, sigma>=0; Lognormal: mu, sigma>0
%         A = -[zeros(size(INPUT.bounds,1),1), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
%             zeros(size(INPUT.bounds,1),numX), INPUT.X, zeros(size(INPUT.bounds,1),numX*INPUT.Spike)];
%         C = zeros(size(INPUT.bounds,1),1);
    case {0,1,2,11,12,23} % Normal: mu, sigma>=0; Logistic: mu, sigma>=0; % Extreme Value: mu, sigma>=0; Lognormal: mu, sigma>0; Loglogistic: mu (mean of log(WTP), negative when the median is below 1), sigma>0
        A = -[zeros(size(INPUT.bounds,1),1), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX), INPUT.X, zeros(size(INPUT.bounds,1),numX*INPUT.Spike)];
        C = zeros(size(INPUT.bounds,1),1);
    case 3 % Generalized Extreme Value % k, sigma>0, mu
        A = -[zeros(size(INPUT.bounds,1),1), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX), INPUT.X, zeros(size(INPUT.bounds,1),numX), zeros(size(INPUT.bounds,1),numX*INPUT.Spike)];
        C = zeros(size(INPUT.bounds,1),1);
    case 4 % tLocationScale % mu, sigma>0, nu>0
        A = [zeros(size(INPUT.bounds,1),1), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX), INPUT.X, zeros(size(INPUT.bounds,1),numX), zeros(size(INPUT.bounds,1),numX*INPUT.Spike)];
        A = -[A; [zeros(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),1), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX), zeros(size(INPUT.bounds,1),numX), INPUT.X, zeros(size(INPUT.bounds,1),numX*INPUT.Spike)]];
        C = zeros(2*size(INPUT.bounds,1),1);
    case 5 % Uniform % min, max
        A = [ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            INPUT.X, zeros(size(INPUT.bounds,1),numX), zeros(size(INPUT.bounds,1),numX*INPUT.Spike)];
        A = [A; -[zeros(size(INPUT.bounds,1),1), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX), INPUT.X, zeros(size(INPUT.bounds,1),numX*INPUT.Spike)]];
        C = [LBc; ... % min <= lower bound
            -UBc]; % max >= upper bound
    case 6 % Johnson SU: gamma, delta>0, mi, sigma>0; (ExpB is handled below by nonlinear constraints)
        A = [zeros(size(INPUT.bounds,1),1), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),2), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX), INPUT.X, zeros(size(INPUT.bounds,1),numX*2), zeros(size(INPUT.bounds,1),numX*INPUT.Spike)];
        A = -[A; [zeros(size(INPUT.bounds,1),3), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX*3), INPUT.X, zeros(size(INPUT.bounds,1),numX*INPUT.Spike)]];
        C = zeros(2*size(INPUT.bounds,1),1);
    case {10,14,31} % Exponential: mu>0; Rayleigh: b0>0; Poisson: lambda>0
        A = -[ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            INPUT.X, zeros(size(INPUT.bounds,1),numX*INPUT.Spike)];
        C = zeros(size(INPUT.bounds,1),1);
    case {13,15,16,18,20} % Weibull: A>0, b0>0; Gamma: a>0, b>0; BirnbaumSaunders: beta>0, gamma>0; InverseGaussian: k>0, sigma>0; Rician: s>=0, sigma>0
        A = [ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            INPUT.X, zeros(size(INPUT.bounds,1),numX), zeros(size(INPUT.bounds,1),numX*INPUT.Spike)];
        A = -[A; [zeros(size(INPUT.bounds,1),1), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX), INPUT.X, zeros(size(INPUT.bounds,1),numX*INPUT.Spike)]];
        C = zeros(2*size(INPUT.bounds,1),1);
    case 17 % Generalized Pareto: k, sigma>0, theta
        A = -[zeros(size(INPUT.bounds,1),1), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX), INPUT.X, zeros(size(INPUT.bounds,1),numX), zeros(size(INPUT.bounds,1),numX*INPUT.Spike)];
        C = zeros(size(INPUT.bounds,1),1);
    case 19 % Nakagami: mu>=0.5, omega>0
        A = [ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            INPUT.X, zeros(size(INPUT.bounds,1),numX), zeros(size(INPUT.bounds,1),numX*INPUT.Spike)];
        A = -[A; [zeros(size(INPUT.bounds,1),1), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX), INPUT.X, zeros(size(INPUT.bounds,1),numX*INPUT.Spike)]];
        C = [-0.5*ones(size(INPUT.bounds,1),1); zeros(size(INPUT.bounds,1),1)];
    case 21 % Johnson SB: gamma, delta>0, xi <= lower bound, xi + lambda >= upper bound (support (xi, xi+lambda))
        A = -[zeros(size(INPUT.bounds,1),1), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),2), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX), INPUT.X, zeros(size(INPUT.bounds,1),numX*2), zeros(size(INPUT.bounds,1),numX*INPUT.Spike)];
        A = [A; [zeros(size(INPUT.bounds,1),2), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX*2), INPUT.X, zeros(size(INPUT.bounds,1),numX), zeros(size(INPUT.bounds,1),numX*INPUT.Spike)]];
        A = [A; -[zeros(size(INPUT.bounds,1),2), ones(size(INPUT.bounds,1),2), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX*2), INPUT.X, INPUT.X, zeros(size(INPUT.bounds,1),numX*INPUT.Spike)]];
        C = [zeros(size(INPUT.bounds,1),1);...
            LBc;...
            -UBc];
    case 22 % Johnson SL: gamma, delta>0, mi<lbound, sigma>0
        A = -[zeros(size(INPUT.bounds,1),1), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),2), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX), INPUT.X, zeros(size(INPUT.bounds,1),numX*2), zeros(size(INPUT.bounds,1),numX*INPUT.Spike)];
        A = [A; [zeros(size(INPUT.bounds,1),2), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX*2), INPUT.X, zeros(size(INPUT.bounds,1),numX), zeros(size(INPUT.bounds,1),numX*INPUT.Spike)]];
        A = [A; [zeros(size(INPUT.bounds,1),3), -ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX*3), -INPUT.X, zeros(size(INPUT.bounds,1),numX*INPUT.Spike)]];
        C = [zeros(size(INPUT.bounds,1),1);...
            LBc;...
            zeros(size(INPUT.bounds,1),1)];
    case 32 % Negative Binomial % R>0 and R is an integer, 0<P<1
        A = [ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            INPUT.X, zeros(size(INPUT.bounds,1),numX), zeros(size(INPUT.bounds,1),numX*INPUT.Spike)];
        A = -[A; [zeros(size(INPUT.bounds,1),1), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX), INPUT.X, zeros(size(INPUT.bounds,1),numX*INPUT.Spike)]];
        A = [A; [zeros(size(INPUT.bounds,1),1), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),INPUT.Spike), ...
            zeros(size(INPUT.bounds,1),numX), INPUT.X, zeros(size(INPUT.bounds,1),numX*INPUT.Spike)]];
        C = [zeros(2*size(INPUT.bounds,1),1);ones(size(INPUT.bounds,1),1)];
end

% spike index (probit) kept within [-8, 8] for each observation (spike probability between 6e-16 and 1 - 6e-16):
% outside this range its gradient vanishes and the optimizer cannot return
if INPUT.Spike
    ASpike_tmp = [zeros(size(INPUT.bounds,1),numDistParam), ones(size(INPUT.bounds,1),1), zeros(size(INPUT.bounds,1),numDistParam*numX), INPUT.X];
    A = [A; ASpike_tmp; -ASpike_tmp];
    C = [C; 8*ones(2*size(INPUT.bounds,1),1)];
end

% constraints that can never bind (C = Inf) are dropped
Keep_tmp = C < Inf;
A = A(Keep_tmp,:);
C = C(Keep_tmp);

% Each constraint is needed only once. The rows above are written for every observation: without covariates they are
% n copies of the same row. fmincon's interior-point algorithm adds a barrier term for every row, so n copies of
% sigma > 0 pushed sigma (nu, delta, lambda, P ...) away from its bound n times as hard, and where the likelihood is
% nearly flat in that direction (t location-scale for large nu, Johnson SU and the truncated normal towards their
% limits, negative binomial towards the Poisson) the optimizer did not come back: it stopped far from the maximum,
% below the log-likelihood of its starting values, with a positive exit flag. Of the rows with the same coefficients
% only the one with the smallest right-hand side binds, so the others are removed. With covariates the rows differ
% between observations and stay; the initial barrier parameter of fmincon (0.1) is then divided by the number of rows
% of each constraint, which gives the same barrier as without covariates.
nRow_tmp = size(A,1);
if nRow_tmp > 0
    [A,~,Row_tmp] = unique(A,'rows','stable');
    C = accumarray(Row_tmp,C,[],@min);
    RowsPerConstr_tmp = size(A,1)/(nRow_tmp/size(INPUT.bounds,1)); % 1 without covariates
    if OptimOptDefault
        INPUT.OptimOpt.InitBarrierParam = 0.1/RowsPerConstr_tmp/size(INPUT.bounds,1); % the objective is divided by the number of observations as well, see below
    end
end

% units used by the optimizer (see "Units of WTP" above) for each parameter and each constraint
UnitScale = Unit_tmp.^[Dim_tmp, zeros(1,INPUT.Spike), reshape(repmat(Dim_tmp,numX,1),1,[]), zeros(1,numX*INPUT.Spike)]';
XScale_tmp = 10.^round(log10(sqrt(mean(INPUT.X.^2,1)))); % the same for covariates in units that are far too large (income) or too small
XScale_tmp(~(XScale_tmp > 100 | XScale_tmp < 0.01) | XScale_tmp == 0) = 1;
UnitScale(numDistParam+INPUT.Spike+1:end) = UnitScale(numDistParam+INPUT.Spike+1:end)./repmat(XScale_tmp',numDistParam+INPUT.Spike,1);
RowScale = ones(size(A,1),1); % units of each constraint
if OptimOptDefault
    RowScale = max(bsxfun(@times,abs(A(:,1:numDistParam)),UnitScale(1:numDistParam)'),[],2);
    RowScale(RowScale == 0) = 1; % spike index
    A = bsxfun(@rdivide,A,RowScale);
    C = C./RowScale;
end
UnitScale(INPUT.ExpB(:)) = 1; % these parameters are logs
UnitScale = UnitScale(INPUT.BActive); % active parameters
ParScale = ones(size(UnitScale)); % the same for the optimizer
if OptimOptDefault
    ParScale = UnitScale;
end

% INPUT.ExpB: a parameter with ExpB = 1 enters the model as exp(b), so a constraint involving it is nonlinear in b:
% A*b_e <= C, where b_e is b with exp() applied to these parameters; such rows are passed to fmincon as nonlinear constraints
NonLin_tmp = any(A(:,INPUT.ExpB(:)) ~= 0,2);
Anl = A(NonLin_tmp,:);
Cnl = C(NonLin_tmp);
A = A(~NonLin_tmp,:);
C = C(~NonLin_tmp);

% optimize over active parameters only (INPUT.BActive); the fixed ones enter the constraints at their values in b0
bFix = b0(:);
bFix = reshape(bFix(~INPUT.BActive),[],1); % column also when b0 is a scalar: b0(false) is 0x0, and C - A(:,[])*[] would be n x 0
C = C - A(:,~INPUT.BActive)*bFix;
A = A(:,INPUT.BActive);
if any(NonLin_tmp)
    nonlcon = @(b) NonLinCon(b,Anl,Cnl,b0,INPUT.BActive,INPUT.ExpB);
else
    nonlcon = [];
end
LLfun = @(b) LL_DistFit(INPUT.bounds,INPUT.X,INPUT.WT,dist,INPUT.Spike,INPUT.RealMin,INPUT.ExpB,BActiveFill(b,b0,INPUT.BActive),INPUT.Censor0);
Results.b0 = b0(:); % starting values (full parameter vector; fixed parameters stay at these values)


% save tmp0

%% Optimization


% [Results.beta, Results.fval, Results.flag, Results.out, Results.grad, Results.hess] = fminunc(@(b) -sum(LL_DistFit(INPUT.bounds,INPUT.X,INPUT.WT, dist,INPUT.Spike,b)), b0, INPUT.OptimOpt);

if  isfield(INPUT,'Algorithm') && ~isempty(INPUT.Algorithm) && isequal(INPUT.Algorithm,'search')

    [Results.beta, Results.fval,Results.flag,Results.out] = fminsearch(@(b) -sum(LLfun(b)), b0(INPUT.BActive),options_tmp);

else
    
    % With the default options fmincon works with -LL divided by the number of observations (and the barrier parameter divided
    % likewise, so that the problem is the same). It starts from a unit Hessian: with the sum over all observations its first
    % steps are as long as the trust region allows, whatever the scale of the parameters, and can end where the likelihood
    % is flat (a shape parameter of 900), from where the optimizer does not return. The iterations and the results are
    % reported for -LL and the parameters in the units of the data (see "Units of WTP" above).
    ObjScale = 1;
    if OptimOptDefault
        ObjScale = size(INPUT.bounds,1);
        INPUT.OptimOpt.OutputFcn = @(x,optimvalues,state) OutputScaled(x,optimvalues,state,ObjScale,ParScale);
    end
    Optimizer = @(bStart) RunOptimizer(@(b) -sum(LLfun(b))/ObjScale,bStart,A,C,nonlcon,INPUT.OptimOpt,ParScale);
    [Results.beta, Results.fval, Results.flag, Results.out, Results.lambda, Results.grad, Results.hess] = Optimizer(b0(INPUT.BActive));

    % Zeros coded in an interval [l, u) can come from the spike or from the distribution, so the model can have two maxima.
    % If the spike vanished (p below 1e-4 for every observation, where the likelihood is flat in the spike index), a second
    % run starts from the estimates of the distribution with the spike at the share of the observations that include 0; the
    % better of the two solutions is kept.
    if INPUT.Spike && b0Auto && INPUT.BActive(numDistParam+1)
        b1 = reshape(BActiveFill(Results.beta,b0,INPUT.BActive),[],1);
        IdxSpikeX = numDistParam*(1+numX)+2:(numDistParam+1)*(1+numX);
        if all(normcdf(b1(numDistParam+1) + INPUT.X*b1(IdxSpikeX)) < 1e-4)
            Hit0_tmp = INPUT.bounds(:,1) <= 0 & (INPUT.bounds(:,2) > 0 | (INPUT.bounds(:,1) == 0 & INPUT.bounds(:,2) == 0));
            b1(numDistParam+1) = min(norminv(max(mean(Hit0_tmp),0.1),0,1),7);
            b1(IdxSpikeX(INPUT.BActive(IdxSpikeX))) = 0;
            cprintf('\nThe spike vanished - second run with another starting value of the spike:\n')
            Results = KeepBetter(Results,Optimizer,b1(INPUT.BActive),b0,INPUT.BActive);
        end
    end

    % The likelihood of the generalized Pareto has a kink where the threshold reaches a class limit, and it ends at the smallest exact
    % value. The threshold is often estimated there (it starts at 0), and at such a point the optimizer cannot move, although k and
    % sigma are not at their maximum. They are therefore estimated for this threshold, and another run starts from there.
    if dist == 17 && b0Auto && INPUT.BActive(3)
        Theta_tmp = false(numB,1);
        Theta_tmp([3, numDistParam+INPUT.Spike+2*numX+(1:numX)]) = true;
        Theta_tmp = Theta_tmp(INPUT.BActive); % threshold and its covariates among the active parameters
        b1 = Results.beta(:);
        options_tmp = INPUT.OptimOpt;
        options_tmp.OutputFcn = [];
        options_tmp.Display = 'off';
        b2 = RunOptimizer(@(b) -sum(LLfun(b.*~Theta_tmp + b1.*Theta_tmp))/ObjScale,b1,A,C,nonlcon,options_tmp,ParScale);
        b2(Theta_tmp) = b1(Theta_tmp);
        cprintf('\nGeneralized Pareto - second run from the estimates of k and sigma for this threshold:\n')
        Results = KeepBetter(Results,Optimizer,b2,b0,INPUT.BActive);
    end

    % With RealMin = 1 an observation with a probability below eps contributes log(eps) and has no influence. A distribution that
    % fits some observations badly (thin tails, skewed data) can accommodate them or give them up, so the likelihood can have
    % several local maxima, and which one is reached depends on the path. If some observations are very unlikely at the
    % solution (below eps, or less than 1e-8 of the median probability or density), three more runs start from the maximum of
    % the likelihood with other limits: 5% of the median, where all of these observations are given up, 1e-7 of the median, and
    % realmin, where none is. The best solution is kept.
    Contr_tmp = LLfun(Results.beta)./INPUT.WT; % NaN for observations with weight 0
    if INPUT.RealMin == 1 && b0Auto && any(Contr_tmp < median(Contr_tmp,'omitnan') + log(1e-8) | Contr_tmp <= log(eps))
        cprintf('\nSome observations are very unlikely under the fitted distribution - three more runs from other starting values:\n')
        LLfunP = @(b) LL_DistFit(INPUT.bounds,INPUT.X,INPUT.WT,dist,INPUT.Spike,0,INPUT.ExpB,BActiveFill(b,b0,INPUT.BActive),INPUT.Censor0);
        options_tmp = INPUT.OptimOpt;
        options_tmp.OutputFcn = [];
        options_tmp.Display = 'off';
        b1 = Results.beta;
        for Limit_tmp = [[0.05, 1e-7]*exp(median(Contr_tmp,'omitnan')), realmin]
            b2 = RunOptimizer(@(b) -sum(max(LLfunP(b),log(Limit_tmp)*INPUT.WT))/ObjScale,b1,A,C,nonlcon,options_tmp,ParScale);
            Results = KeepBetter(Results,Optimizer,b2,b0,INPUT.BActive);
        end
    end

    Results.fval = Results.fval*ObjScale;
    Results.grad = Results.grad*ObjScale;
    Results.hess = Results.hess*ObjScale;
    Results.lambda = structfun(@(v) v*ObjScale,Results.lambda,'UniformOutput',false);
    Results.lambda.ineqlin = Results.lambda.ineqlin./RowScale(~NonLin_tmp);
    if any(NonLin_tmp)
        Results.lambda.ineqnonlin = Results.lambda.ineqnonlin./RowScale(NonLin_tmp);
    end
    Results.out.firstorderopt = Results.out.firstorderopt*ObjScale;

end

if Results.flag <= 0
    cprintf(rgb('DarkOrange'), ['WARNING: The optimizer stopped without convergence (exit flag ',num2str(Results.flag),') - check the results, consider increasing INPUT.MaxIter or changing the starting values \n'])
end

% -sum(LL_DistFit(INPUT.bounds,INPUT.X,INPUT.WT, dist,INPUT.Spike,b0))

% save tmp1
% return

%% generate output


Results.beta = Results.beta(:); % active parameters only (until the covariance matrix is computed)
Results.fval = -Results.fval;
Results.RealMin = INPUT.RealMin;
Results.Spike = INPUT.Spike; % zero inflation
Results.Censor0 = INPUT.Censor0; % censoring at 0
Results.SpikeCensored = INPUT.Censor0; % kept for compatibility (INPUT.Spike = 2)
Results.BActive = INPUT.BActive;

% Covariance matrix of the estimates (inverse of Results.hess):
% 3 - observed Hessian of -LL (numerical, DERIVESTsuite hessian; default)
% 2 - BHHH (outer product of gradients), observation-level Jacobian from DERIVESTsuite jacobianest
% 1 - BHHH (outer product of gradients), observation-level Jacobian from finite differences (numdiff)
% 0 - Hessian approximation retained from fmincon (not available for fminsearch, which then uses 1)
% If the matrix is not positive definite, the next method is tried (3 -> 2 -> 1); Results.HessEstFix records the one used.
if INPUT.HessEstFix == 0 && isequal(INPUT.Algorithm,'search')
    INPUT.HessEstFix = 1;
end

% The numerical derivatives of DERIVESTsuite (hessian, jacobianest) also evaluate the likelihood far from the estimates
% (up to 100 times each parameter). With INPUT.RealMin = 1 every contribution is at the floor log(eps) there, on both
% sides of the estimate, and such an exactly flat stretch is taken for a derivative of 0 known without error: mixed
% second derivatives were set to 0 (standard errors as if the parameters were uncorrelated) and the scores of many
% observations were 0 in the BHHH matrix. These two functions therefore get the likelihood without the floor (-Inf or
% NaN far from the estimates, which they skip); contributions at the floor at the estimates stay constant, as before.
LLfunD = LLfun;
if INPUT.RealMin == 1
    LLfun0 = @(b) LL_DistFit(INPUT.bounds,INPUT.X,INPUT.WT,dist,INPUT.Spike,0,INPUT.ExpB,BActiveFill(b,b0,INPUT.BActive),INPUT.Censor0);
    LLhat = LLfun(Results.beta);
    AtFloor = ~(LLfun0(Results.beta) == LLhat);
    LLfunD = @(b) LLNoFloor(b,LLfun0,LLhat,AtFloor);
end

if INPUT.HessEstFix == 3
    % hessian takes steps of up to 100 times a positive parameter, but of 2 units at most if it is negative (or close to 0): for
    % an estimate of -40 000 with a standard error of 15 000 only rounding errors would be left. It therefore gets the absolute
    % values of the parameters in the units used by the optimizer (UnitScale).
    Scale_tmp = UnitScale.*(2*(Results.beta >= 0) - 1);
    Results.hess = hessian(@(B) -sum(LLfunD(B.*Scale_tmp)),Results.beta./Scale_tmp)./(Scale_tmp*Scale_tmp');
    Results.ihess = inv(Results.hess);
    [~,err] = cholcov(Results.ihess);
    if err ~= 0
        cprintf(rgb('DarkOrange'), 'WARNING: The inverse of the observed Hessian is not positive semi-definite - using BHHH (outer product of gradients) instead \n')
        INPUT.HessEstFix = 2;
    end
end

if INPUT.HessEstFix == 2
%     Results.jacobian2 = jacobianest(@(B) LL_DistFit(INPUT.bounds,INPUT.X,INPUT.WT,dist,INPUT.Spike,B),Results.beta);
    jacobian = bsxfun(@rdivide,jacobianest(@(B) LLfunD(B.*UnitScale),Results.beta./UnitScale),UnitScale');
    % A contribution can be flat far from the estimates without any floor: with a spike an interval that includes 0 gives
    % log(p + (1-p)*P(interval)), and P(interval) vanishes on both sides. jacobianest can then return a score of (nearly) 0.
    % All scores are compared with finite differences (step relative to the parameter) and taken from them where the two
    % differ by more than 0.1% of the root mean square score of the parameter.
    Scale_tmp = max(abs(Results.beta),0.01*UnitScale);
    jacobian_tmp = numdiff(@(z) LLfunD(Results.beta + Scale_tmp.*(z - 1)),LLfunD(Results.beta),ones(size(Results.beta)),true);
    jacobian_tmp = bsxfun(@rdivide,jacobian_tmp,Scale_tmp');
    Diff_tmp = bsxfun(@gt,abs(jacobian - jacobian_tmp),1e-3*sqrt(mean(jacobian_tmp.^2,1)));
    jacobian(Diff_tmp) = jacobian_tmp(Diff_tmp);
    Results.hess = jacobian'*jacobian;
    Results.ihess = inv(Results.hess);
    [~,err] = cholcov(Results.ihess);
    if err ~= 0
        cprintf(rgb('DarkOrange'), 'WARNING: AVC is not positive semi-definite - trying a different Hessian approximation method \n')
        INPUT.HessEstFix = 1;
    end
end

if INPUT.HessEstFix == 1
    f = LLfun(Results.beta);
    jacobian = bsxfun(@rdivide,numdiff(@(B) LLfun(B.*UnitScale),f,Results.beta./UnitScale,isequal(INPUT.OptimOpt.FinDiffType,'central')),UnitScale');
    Results.hess = jacobian'*jacobian;
    Results.ihess = inv(Results.hess);
    [~,err] = cholcov(Results.ihess);
    if err ~= 0
        cprintf(rgb('DarkOrange'), 'WARNING: AVC is not positive semi-definite - no standard errors: the model is not identified, or an estimate lies at the limit of its range \n')
    end
end

if INPUT.HessEstFix == 0
    Results.ihess = inv(Results.hess);
    [~,err] = cholcov(Results.ihess);
    if err ~= 0
        cprintf(rgb('DarkOrange'), 'WARNING: AVC is not positive semi-definite - try a different Hessian approximation method using HessEstFix \n')
    end
end
Results.HessEstFix = INPUT.HessEstFix; % method actually used for the covariance matrix

if numBActive < numB % back to the full parameter vector: fixed parameters have zero rows and columns in hess and ihess, s.e. = NaN
    Results.beta = reshape(BActiveFill(Results.beta,b0,INPUT.BActive),[],1);
    hess_tmp = zeros(numB);
    hess_tmp(INPUT.BActive,INPUT.BActive) = Results.hess;
    Results.hess = hess_tmp;
    ihess_tmp = zeros(numB);
    ihess_tmp(INPUT.BActive,INPUT.BActive) = Results.ihess;
    Results.ihess = ihess_tmp;
end

Results.std = sqrt(diag(Results.ihess));
Results.std(logical(imag(Results.std))) = NaN;
Results.std(~INPUT.BActive) = NaN;
Results.pv = pv(Results.beta,Results.std);
Results.pv(~INPUT.BActive) = NaN;
Results.stars = cell(size(Results.beta));
Results.stars(Results.pv < 0.01) = {'***'};
Results.stars((Results.pv >= 0.01) & (Results.pv < 0.05)) = {'** '};
Results.stars((Results.pv >= 0.05) & (Results.pv < 0.1)) = {'* '};
Results.stars(Results.pv >= 0.1) = {' '};
Results.stars(isnan(Results.pv)) = {' '};

betaX = Results.beta(numDistParam+INPUT.Spike+1:end);
betaX = num2cell(reshape(betaX,numX,numDistParam+INPUT.Spike));
stdX = Results.std(numDistParam+INPUT.Spike+1:end);
stdX = num2cell(reshape(stdX,numX,numDistParam+INPUT.Spike));
pvX = Results.pv(numDistParam+INPUT.Spike+1:end);
pvX = num2cell(reshape(pvX,numX,numDistParam+INPUT.Spike));
starsX = Results.stars(numDistParam+INPUT.Spike+1:end);
starsX = reshape(starsX,numX,numDistParam+INPUT.Spike);

R_out(1,1) = {['Fitted ',Distributions{[Distributions{:,1}]==dist,2},' distribution parameters']};
R_out(4,1) = {'dist. parameters:'};
head = {'var.','coef.',[],'s.e.','p-value'};
switch dist
    case 0 % normal
        R_out(2,2) = {'mu'};
        R_out(2,6) = {'sigma'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
    case 1 % logistic % mu, sigma
        R_out(2,2) = {'mu'};
        R_out(2,6) = {'sigma'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
    case 2 % Extreme Value
        R_out(2,2) = {'mu'};
        R_out(2,6) = {'sigma'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
    case 3 % Generalized Extreme Value % k, sigma, mu
        R_out(2,2) = {'k'};
        R_out(2,6) = {'sigma'};
        R_out(2,10) = {'mu'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
        R_out(3,10:13) = head(2:5);
    case 4 % tLocationScale % mu, sigma>0, nu>0
        R_out(2,2) = {'mu'};
        R_out(2,6) = {'sigma'};
        R_out(2,10) = {'nu'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
        R_out(3,10:13) = head(2:5);
    case 5 % uniform
        R_out(2,2) = {'min'};
        R_out(2,6) = {'max'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
    case 6 % Johnson SU % gamma, delta>0, xi, sigma>0
        R_out(2,2) = {'gamma'};
        R_out(2,6) = {'delta'};
        R_out(2,10) = {'xi'};
        R_out(2,14) = {'lambda'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
        R_out(3,10:13) = head(2:5);
        R_out(3,14:17) = head(2:5);
    case 10 % exponential % mu
        R_out(2,2) = {'mu'};
        R_out(3,1:5) = head;
    case 11 % lognormal % mu, sigma
        R_out(2,2) = {'mu'};
        R_out(2,6) = {'sigma'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
    case 12 % loglogistic % mu, sigma
        R_out(2,2) = {'mu'};
        R_out(2,6) = {'sigma'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
    case 13 % Weibull % A, B
        R_out(2,2) = {'A'};
        R_out(2,6) = {'B'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
    case 14 % Rayleigh % B
        R_out(2,2) = {'B'};
        R_out(3,1:5) = head;
    case 15 % Gamma % a, b
        R_out(2,2) = {'a'};
        R_out(2,6) = {'b'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
    case 16 % BirnbaumSaunders % beta, gamma
        R_out(2,2) = {'beta'};
        R_out(2,6) = {'gamma'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
    case 17 % Generalized Pareto % k, sigma, theta
        R_out(2,2) = {'k'};
        R_out(2,6) = {'sigma'};
        R_out(2,10) = {'theta'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
        R_out(3,10:13) = head(2:5);
    case 18 % InverseGaussian % mu, lambda
        R_out(2,2) = {'mu'};
        R_out(2,6) = {'lambda'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
    case 19 % Nakagami % mu, omega
        R_out(2,2) = {'mu'};
        R_out(2,6) = {'omega'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
    case 20 % Rician % s, sigma
        R_out(2,2) = {'s'};
        R_out(2,6) = {'sigma'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
    case 21 % Johnson SB % gamma delta xi lambda
        R_out(2,2) = {'gamma'};
        R_out(2,6) = {'delta'};
        R_out(2,10) = {'xi'};
        R_out(2,14) = {'lambda'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
        R_out(3,10:13) = head(2:5);
        R_out(3,14:17) = head(2:5);
    case 22 % Johnson SL % gamma delta xi lambda
        R_out(2,2) = {'gamma'};
        R_out(2,6) = {'delta'};
        R_out(2,10) = {'xi'};
        R_out(2,14) = {'lambda'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
        R_out(3,10:13) = head(2:5);
        R_out(3,14:17) = head(2:5);
        % % case x % Burr
        % % pd = fitdist(midpoint,'Burr','Options',OptimOptFit); % Error - Parto distribution fits better
        % % b0 = pd.ParameterValues; %
        % % elseif dist==23 % generalized inverse Gaussian
        % % % b0 =
        % % elseif dist==24 % sinh-arcsinh
        % % % b0 =
    case 23 % truncated normal
        R_out(2,2) = {'mu'};
        R_out(2,6) = {'sigma'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);        
        
    case 31 % Poisson % lambda
        R_out(2,2) = {'lambda'};
        R_out(3,1:5) = head;
    case 32 % negative binomial % R, P
        R_out(2,2) = {'R'};
        R_out(2,6) = {'P'};
        R_out(3,1:5) = head;
        R_out(3,6:9) = head(2:5);
end

for i = 1:numDistParam
    if INPUT.ExpB(i) % the estimate is the log of the parameter
        R_out{2,2+(i-1)*4} = ['log(',R_out{2,2+(i-1)*4},')'];
    end
    R_out(4,2+(i-1)*4:2+(i-1)*4+3) = [Results.beta(i),Results.stars(i),Results.std(i),Results.pv(i)];
end

if INPUT.Spike
    R_out(2,1+4*numDistParam+1) = {'spike'};
    R_out(3,1+4*numDistParam+1:1+4*numDistParam+4) = head(2:5);
    R_out(4,1+4*numDistParam+1:1+4*numDistParam+4) = [Results.beta(numDistParam+1),Results.stars(numDistParam+1),Results.std(numDistParam+1),Results.pv(numDistParam+1)];
end

if numX > 0
    R_out(5:numX+4,1) = INPUT.NamesX;
    for i = 1:numDistParam
        R_out(5:numX+4,2+(i-1)*4:2+(i-1)*4+3) = [betaX(:,i),starsX(:,i),stdX(:,i),pvX(:,i)];
    end
    if INPUT.Spike
        R_out(5:numX+4,1+4*numDistParam+1:1+4*numDistParam+4) = [betaX(:,numDistParam+1),starsX(:,numDistParam+1),stdX(:,numDistParam+1),pvX(:,numDistParam+1)];
    end
end

R_out(numX+6,1) = {'Model diagnostics:'};
R_out(numX+7:numX+11,1) = {'LL';'AIC/n';'BIC/n';'n';'k'};
R_out(numX+7:numX+11,2) = num2cell([Results.fval; (2*numBActive-2*Results.fval)/size(INPUT.bounds,1); (log(size(INPUT.bounds,1))*numBActive-2*Results.fval)/size(INPUT.bounds,1); size(INPUT.bounds,1); numBActive]);

Results.R_out = R_out;
Results.AIC = (2*numBActive-2*Results.fval)/size(INPUT.bounds,1);
Results.AICc = ((2*numBActive-2*Results.fval) + 2*numBActive*(numBActive+1)/(size(INPUT.bounds,1)-numBActive-1))/size(INPUT.bounds,1);
Results.BIC = (log(size(INPUT.bounds,1))*numBActive-2*Results.fval)/size(INPUT.bounds,1);
Results.ModelDiagnostics = [Results.fval; (2*numBActive-2*Results.fval)/size(INPUT.bounds,1); (log(size(INPUT.bounds,1))*numBActive-2*Results.fval)/size(INPUT.bounds,1); size(INPUT.bounds,1); numBActive];


%% display the results

cprintf('\n\nFitted '); cprintf('*blue',[Distributions{[Distributions{:,1}]==dist,2},' ']); cprintf('distribution parameters:\n')
if INPUT.Censor0
    cprintf('(censoring at 0: observed WTP = max(WTP*,0), P(WTP = 0) includes F(0); descriptive statistics refer to the observed WTP)\n')
end

[~,mCW1] = CellColumnWidth(R_out(4:4+numX,:)); % width and max width of each column
spacing = 2;
spacing2 = 2;
precision = 4;

if size(R_out,2) == 5
    fprintf('%*s%-*s\n',sum(mCW1(1:3))+spacing*2+precision+1,'',sum(mCW1(4:5))+(spacing+precision+1)*2, R_out{2,2})
    fprintf('%-*s%*s%3s%*s%*s\n',mCW1(1)+spacing,R_out{3,1}, mCW1(2)+spacing+precision+1,R_out{3,2}, R_out{3,3}, mCW1(4)+spacing+precision,R_out{3,4}, mCW1(5)+spacing+precision+2,R_out{3,5})
    for i=4:4+numX
        fprintf('%-*s% *.*f%-3s% *.*f% *.*f\n',mCW1(1)+spacing,R_out{i,1}, mCW1(2)+spacing+precision+1,precision,R_out{i,2}, R_out{i,3}, mCW1(4)+spacing+precision+1,precision,R_out{i,4}, mCW1(5)+spacing+precision+1,precision,R_out{i,5})
    end
elseif size(R_out,2) == 9
    fprintf('%*s%-*s%*s%*s%-*s\n',sum(mCW1(1:3))+spacing*2+precision+1,'',sum(mCW1(4:5))+(spacing+precision+1)*2, R_out{2,2}, ...
        spacing2+spacing, '', ...
        sum(mCW1(6:7))+precision+1,'', sum(mCW1(8:9))+(spacing+precision+1)*2, R_out{2,6})
    fprintf('%-*s%*s%3s%*s%*s%s%*s%3s%*s%*s\n',mCW1(1)+spacing,R_out{3,1}, mCW1(2)+spacing+precision+1,R_out{3,2}, R_out{3,3}, mCW1(4)+spacing+precision,R_out{3,4}, mCW1(5)+spacing+precision+2,R_out{3,5},...
        blanks(spacing2),...
        mCW1(6)+spacing+precision+1,R_out{3,6}, R_out{3,7}, mCW1(8)+spacing+precision,R_out{3,8}, mCW1(9)+spacing+precision+2,R_out{3,9})
    for i=4:4+numX
        fprintf('%-*s% *.*f%-3s% *.*f% *.*f%s% *.*f%-3s% *.*f% *.*f\n',mCW1(1)+spacing,R_out{i,1}, mCW1(2)+spacing+precision+1,precision,R_out{i,2}, R_out{i,3}, mCW1(4)+spacing+precision+1,precision,R_out{i,4}, mCW1(5)+spacing+precision+1,precision,R_out{i,5},...
            blanks(spacing2),...
            mCW1(6)+spacing+precision+1,precision,R_out{i,6}, R_out{i,7}, mCW1(8)+spacing+precision+1,precision,R_out{i,8}, mCW1(9)+spacing+precision+1,precision,R_out{i,9})
    end
    
elseif size(R_out,2) == 13
    fprintf('%*s%-*s%*s%*s%-*s%*s%*s%-*s\n',sum(mCW1(1:3))+spacing*2+precision+1,'',sum(mCW1(4:5))+(spacing+precision+1)*2, R_out{2,2}, ...
        spacing2+spacing, '', ...
        sum(mCW1(6:7))+precision+1,'', sum(mCW1(8:9))+(spacing+precision+1)*2, R_out{2,6},...
        spacing2+spacing, '', ...
        sum(mCW1(10:11))+precision+1,'', sum(mCW1(12:13))+(spacing+precision+1)*2, R_out{2,10})
    fprintf('%-*s%*s%3s%*s%*s%s%*s%3s%*s%*s%s%*s%3s%*s%*s\n',mCW1(1)+spacing,R_out{3,1}, mCW1(2)+spacing+precision+1,R_out{3,2}, R_out{3,3}, mCW1(4)+spacing+precision,R_out{3,4}, mCW1(5)+spacing+precision+2,R_out{3,5},...
        blanks(spacing2),...
        mCW1(6)+spacing+precision+1,R_out{3,6}, R_out{3,7}, mCW1(8)+spacing+precision,R_out{3,8}, mCW1(9)+spacing+precision+2,R_out{3,9},...
        blanks(spacing2),...
        mCW1(10)+spacing+precision+1,R_out{3,10}, R_out{3,11}, mCW1(12)+spacing+precision,R_out{3,12}, mCW1(13)+spacing+precision+2,R_out{3,13})
    for i=4:4+numX
        fprintf('%-*s% *.*f%-3s% *.*f% *.*f%s% *.*f%-3s% *.*f% *.*f%s% *.*f%-3s% *.*f% *.*f\n',mCW1(1)+spacing,R_out{i,1}, mCW1(2)+spacing+precision+1,precision,R_out{i,2}, R_out{i,3}, mCW1(4)+spacing+precision+1,precision,R_out{i,4}, mCW1(5)+spacing+precision+1,precision,R_out{i,5},...
            blanks(spacing2),...
            mCW1(6)+spacing+precision+1,precision,R_out{i,6}, R_out{i,7}, mCW1(8)+spacing+precision+1,precision,R_out{i,8}, mCW1(9)+spacing+precision+1,precision,R_out{i,9},...
            blanks(spacing2),...
            mCW1(10)+spacing+precision+1,precision,R_out{i,10}, R_out{i,11}, mCW1(12)+spacing+precision+1,precision,R_out{i,12}, mCW1(13)+spacing+precision+1,precision,R_out{i,13})
    end
elseif size(R_out,2) == 17
    fprintf('%*s%-*s%*s%*s%-*s%*s%*s%-*s%*s%*s%-*s\n',sum(mCW1(1:3))+spacing*2+precision+1,'',sum(mCW1(4:5))+(spacing+precision+1)*2, R_out{2,2}, ...
        spacing2+spacing, '', ...
        sum(mCW1(6:7))+precision+1,'', sum(mCW1(8:9))+(spacing+precision+1)*2, R_out{2,6}, ...
        spacing2+spacing, '', ...
        sum(mCW1(10:11))+precision+1,'', sum(mCW1(12:13))+(spacing+precision+1)*2, R_out{2,10}, ...
        spacing2+spacing, '', ...
        sum(mCW1(14:15))+precision+1,'', sum(mCW1(16:17))+(spacing+precision+1)*2, R_out{2,14})
    fprintf('%-*s%*s%3s%*s%*s%s%*s%3s%*s%*s%s%*s%3s%*s%*s%s%*s%3s%*s%*s\n',mCW1(1)+spacing,R_out{3,1}, mCW1(2)+spacing+precision+1,R_out{3,2}, R_out{3,3}, mCW1(4)+spacing+precision,R_out{3,4}, mCW1(5)+spacing+precision+2,R_out{3,5},...
        blanks(spacing2),...
        mCW1(6)+spacing+precision+1,R_out{3,6}, R_out{3,7}, mCW1(8)+spacing+precision,R_out{3,8}, mCW1(9)+spacing+precision+2,R_out{3,9},...
        blanks(spacing2),...
        mCW1(10)+spacing+precision+1,R_out{3,10}, R_out{3,11}, mCW1(12)+spacing+precision,R_out{3,12}, mCW1(13)+spacing+precision+2,R_out{3,13},...
        blanks(spacing2),...
        mCW1(14)+spacing+precision+1,R_out{3,14}, R_out{3,15}, mCW1(16)+spacing+precision,R_out{3,16}, mCW1(17)+spacing+precision+2,R_out{3,17})
    for i=4:4+numX
        fprintf('%-*s% *.*f%-3s% *.*f% *.*f%s% *.*f%-3s% *.*f% *.*f%s% *.*f%-3s% *.*f% *.*f%s% *.*f%-3s% *.*f% *.*f\n',mCW1(1)+spacing,R_out{i,1}, mCW1(2)+spacing+precision+1,precision,R_out{i,2}, R_out{i,3}, mCW1(4)+spacing+precision+1,precision,R_out{i,4}, mCW1(5)+spacing+precision+1,precision,R_out{i,5},...
            blanks(spacing2),...
            mCW1(6)+spacing+precision+1,precision,R_out{i,6}, R_out{i,7}, mCW1(8)+spacing+precision+1,precision,R_out{i,8}, mCW1(9)+spacing+precision+1,precision,R_out{i,9},...
            blanks(spacing2),...
            mCW1(10)+spacing+precision+1,precision,R_out{i,10}, R_out{i,11}, mCW1(12)+spacing+precision+1,precision,R_out{i,12}, mCW1(13)+spacing+precision+1,precision,R_out{i,13},...
            blanks(spacing2),...
            mCW1(14)+spacing+precision+1,precision,R_out{i,14}, R_out{i,15}, mCW1(16)+spacing+precision+1,precision,R_out{i,16}, mCW1(17)+spacing+precision+1,precision,R_out{i,17})
    end
elseif size(R_out,2) == 21
    fprintf('%*s%-*s%*s%*s%-*s%*s%*s%-*s%*s%*s%-*s%*s%*s%-*s\n',sum(mCW1(1:3))+spacing*2+precision+1,'',sum(mCW1(4:5))+(spacing+precision+1)*2, R_out{2,2}, ...
        spacing2+spacing, '', ...
        sum(mCW1(6:7))+precision+1,'', sum(mCW1(8:9))+(spacing+precision+1)*2, R_out{2,6}, ...
        spacing2+spacing, '', ...
        sum(mCW1(10:11))+precision+1,'', sum(mCW1(12:13))+(spacing+precision+1)*2, R_out{2,10}, ...
        spacing2+spacing, '', ...
        sum(mCW1(14:15))+precision+1,'', sum(mCW1(16:17))+(spacing+precision+1)*2, R_out{2,14}, ...
        spacing2+spacing, '', ...
        sum(mCW1(18:19))+precision+1,'', sum(mCW1(20:21))+(spacing+precision+1)*2, R_out{2,18})
    fprintf('%-*s%*s%3s%*s%*s%s%*s%3s%*s%*s%s%*s%3s%*s%*s%s%*s%3s%*s%*s%s%*s%3s%*s%*s\n',mCW1(1)+spacing,R_out{3,1}, mCW1(2)+spacing+precision+1,R_out{3,2}, R_out{3,3}, mCW1(4)+spacing+precision,R_out{3,4}, mCW1(5)+spacing+precision+2,R_out{3,5},...
        blanks(spacing2),...
        mCW1(6)+spacing+precision+1,R_out{3,6}, R_out{3,7}, mCW1(8)+spacing+precision,R_out{3,8}, mCW1(9)+spacing+precision+2,R_out{3,9},...
        blanks(spacing2),...
        mCW1(10)+spacing+precision+1,R_out{3,10}, R_out{3,11}, mCW1(12)+spacing+precision,R_out{3,12}, mCW1(13)+spacing+precision+2,R_out{3,13},...
        blanks(spacing2),...
        mCW1(14)+spacing+precision+1,R_out{3,14}, R_out{3,15}, mCW1(16)+spacing+precision,R_out{3,16}, mCW1(17)+spacing+precision+2,R_out{3,17},...
        blanks(spacing2),...
        mCW1(18)+spacing+precision+1,R_out{3,18}, R_out{3,19}, mCW1(20)+spacing+precision,R_out{3,20}, mCW1(21)+spacing+precision+2,R_out{3,21})
    for i=4:4+numX
        fprintf('%-*s% *.*f%-3s% *.*f% *.*f%s% *.*f%-3s% *.*f% *.*f%s% *.*f%-3s% *.*f% *.*f%s% *.*f%-3s% *.*f% *.*f%s% *.*f%-3s% *.*f% *.*f\n',mCW1(1)+spacing,R_out{i,1}, mCW1(2)+spacing+precision+1,precision,R_out{i,2}, R_out{i,3}, mCW1(4)+spacing+precision+1,precision,R_out{i,4}, mCW1(5)+spacing+precision+1,precision,R_out{i,5},...
            blanks(spacing2),...
            mCW1(6)+spacing+precision+1,precision,R_out{i,6}, R_out{i,7}, mCW1(8)+spacing+precision+1,precision,R_out{i,8}, mCW1(9)+spacing+precision+1,precision,R_out{i,9},...
            blanks(spacing2),...
            mCW1(10)+spacing+precision+1,precision,R_out{i,10}, R_out{i,11}, mCW1(12)+spacing+precision+1,precision,R_out{i,12}, mCW1(13)+spacing+precision+1,precision,R_out{i,13},...
            blanks(spacing2),...
            mCW1(14)+spacing+precision+1,precision,R_out{i,14}, R_out{i,15}, mCW1(16)+spacing+precision+1,precision,R_out{i,16}, mCW1(17)+spacing+precision+1,precision,R_out{i,17},...
            blanks(spacing2),...
            mCW1(18)+spacing+precision+1,precision,R_out{i,18}, R_out{i,19}, mCW1(20)+spacing+precision+1,precision,R_out{i,20}, mCW1(21)+spacing+precision+1,precision,R_out{i,21})
    end
end

fprintf('\n%s\n',R_out{6+numX,1})
[~,mCW2] = CellColumnWidth(R_out(7+numX:11+numX,1:2)); % width and max width of each column
fprintf('%-*s% *.*f\n',mCW2(1)+spacing+spacing2,R_out{7+numX,1}, mCW2(2)+precision+1,precision,R_out{7+numX,2})
fprintf('%-*s% *.*f\n',mCW2(1)+spacing+spacing2,R_out{8+numX,1}, mCW2(2)+precision+1,precision,R_out{8+numX,2})
fprintf('%-*s% *.*f\n',mCW2(1)+spacing+spacing2,R_out{9+numX,1}, mCW2(2)+precision+1,precision,R_out{9+numX,2})
fprintf('%-*s% *d\n',mCW2(1)+spacing+spacing2,R_out{10+numX,1}, mCW2(2),R_out{10+numX,2})
fprintf('%-*s% *d\n',mCW2(1)+spacing+spacing2,R_out{11+numX,1}, mCW2(2),R_out{11+numX,2})

Results.stats = NaN(4,12+(INPUT.Spike || INPUT.Censor0)+INPUT.Spike); % filled in by SimStats

% save sim_tmp
% return


if INPUT.SimStats

    if err ~= 0
        cprintf(rgb('DarkOrange'), 'WARNING: AVC is not positive semi-definite - aborting simulation of descriptive statistics \n')
    else

        sim1 = 1e3; % parameter draws
        sim2 = 1e3; % WTP draws for each parameter draw

        Bi = mvnrnd(Results.beta,Results.ihess,sim1)'; % draw parameter distributions taking uncertainty (standard errors) into account
        Bi(INPUT.ExpB(:),:) = exp(Bi(INPUT.ExpB(:),:)); % as in LL_DistFit: exp() of the parameters with ExpB = 1

        bDist = Bi(1:numDistParam,:); % numDistParam x sim1

        if INPUT.Spike
            if numX > 0 % Spike and X
                meanX = mean(bsxfun(@times,INPUT.X,INPUT.WT));
                for i = 1:numDistParam
                    %   bDist = bDist + repmat(meanX,[1,numDistParam])*Bi(numDistParam+1+1:numDistParam+1 + numDistParam*numX,:);
                    bDist(i,:) = bDist(i,:) + meanX*Bi(numDistParam+1+1+numX*(i-1):numDistParam+1 + numX*i,:);
                end
                bSpike = Bi(numDistParam+1,:) + meanX*Bi(numDistParam*(1+numX)+1+1:(numDistParam+1)*(1+numX),:);
                pSpike = normcdf(bSpike); % 1 x sim1
            else % Spike only
                bSpike = Bi(numDistParam+1,:);
                pSpike = normcdf(bSpike); % 1 x sim1
            end
        else
            if numX > 0 % X only
                meanX = mean(bsxfun(@times,INPUT.X,INPUT.WT));
                for i = 1:numDistParam
                    bDist(i,:) = bDist(i,:) + meanX*Bi(numDistParam+1+numX*(i-1):numDistParam+numX*i,:);
                end
                % bDist = bDist + repmat(meanX,[1,numDistParam])*Bi(numDistParam+1:numDistParam*(1+numX),:);
            else % baseline distribution only
                % bDist only
            end
        end

        Bmtx(sim1,sim2) = 0;
        switch dist
            case 0 % normal
                for i = 1:sim1
                    Bmtx(i,:) = random('normal',bDist(1,i),bDist(2,i),[1,sim2]);
                end
            case 1 % logistic % mu, sigma
                for i = 1:sim1
                    Bmtx(i,:) = random('logistic',bDist(1,i),bDist(2,i),[1,sim2]);
                end
            case 2 % Extreme Value % mu sigma
                for i = 1:sim1
                    Bmtx(i,:) = random('Extreme Value',bDist(1,i),bDist(2,i),[1,sim2]);
                end
            case 3 % Generalized Extreme Value % k, sigma, mu
                for i = 1:sim1
                    Bmtx(i,:) = random('Generalized Extreme Value',bDist(1,i),bDist(2,i),bDist(3,i),[1,sim2]);
                end
            case 4 % tLocationScale % mu, sigma, nu
                for i = 1:sim1
                    Bmtx(i,:) = random('tlocationscale',bDist(1,i),bDist(2,i),bDist(3,i),[1,sim2]);
                end
            case 5 % uniform
                for i = 1:sim1
                    Bmtx(i,:) = random('unif',bDist(1,i),bDist(2,i),[1,sim2]);
                end
            case 6 % Johnson SU % gamma, delta, mi, sigma                
                for i = 1:sim1                    
                    if any(bDist([2,4],i) <= 0) % gamma, delta>0, xi, sigma>0
                        Bmtx(i,:) = NaN;
                    else                        
                        Bmtx(i,:) = JohnsonRND('SU',bDist(1,i),bDist(2,i),bDist(3,i),bDist(4,i),[1,sim2]);
                    end
                end
            case 10 % exponential % mu
                for i = 1:sim1
                    Bmtx(i,:) = random('exp',bDist(1,i),[1,sim2]);
                end
            case 11 % lognormal % mu, sigma
                for i = 1:sim1
                    Bmtx(i,:) = random('logn',bDist(1,i),bDist(2,i),[1,sim2]);
                end
            case 12 % loglogistic % mu, sigma
                for i = 1:sim1
                    Bmtx(i,:) = random('loglogistic',bDist(1,i),bDist(2,i),[1,sim2]);
                end
            case 13 % Weibull % A, B
                for i = 1:sim1
                    Bmtx(i,:) = random('wbl',bDist(1,i),bDist(2,i),[1,sim2]);
                end
            case 14 % Rayleigh % B
                for i = 1:sim1
                    Bmtx(i,:) = random('rayl',bDist(1,i),[1,sim2]);
                end
            case 15 % Gamma % a, b
                for i = 1:sim1
                    Bmtx(i,:) = random('gam',bDist(1,i),bDist(2,i),[1,sim2]);
                end
            case 16 % BirnbaumSaunders % beta, gamma
                for i = 1:sim1
                    Bmtx(i,:) = random('birnbaumsaunders',bDist(1,i),bDist(2,i),[1,sim2]);
                end
            case 17 % Generalized Pareto % k, sigma, theta
                for i = 1:sim1
                    Bmtx(i,:) = random('gp',bDist(1,i),bDist(2,i),bDist(3,i),[1,sim2]);
                end
            case 18 % InverseGaussian % k, sigma
                for i = 1:sim1
                    Bmtx(i,:) = random('inversegaussian',bDist(1,i),bDist(2,i),[1,sim2]);
                end
            case 19 % Nakagami % mu, omega
                for i = 1:sim1
                    Bmtx(i,:) = random('nakagami',bDist(1,i),bDist(2,i),[1,sim2]);
                end
            case 20 % Rician % s, sigma
                for i = 1:sim1
                    Bmtx(i,:) = random('rician',bDist(1,i),bDist(2,i),[1,sim2]);
                end
            case 21 % Johnson SB % gamma, delta, mi, sigma
               for i = 1:sim1
                    if any(bDist([2,4],i) <= 0) % gamma, delta>0, xi, sigma>0
                        Bmtx(i,:) = NaN;
                    else                        
                        Bmtx(i,:) = JohnsonRND('SB',bDist(1,i),bDist(2,i),bDist(3,i),bDist(4,i),[1,sim2]);
                    end
                end
            case 22 % Johnson SL % gamma, delta, mi, sigma
                for i = 1:sim1
                    if any(bDist([2,4],i) <= 0) % gamma, delta>0, xi, sigma>0
                        Bmtx(i,:) = NaN;
                    else                        
                        Bmtx(i,:) = JohnsonRND('SL',bDist(1,i),bDist(2,i),bDist(3,i),bDist(4,i),[1,sim2]);
                    end
                end
            case 23 % truncated normal
                for i = 1:sim1
%                     pd = makedist('Normal',bDist(1,i),bDist(2,i));
%                     pd = truncate(pd,0,+Inf)
%                     Bmtx(i,:) = random('normal',bDist(1,i),bDist(2,i),[1,sim2]);
                    % normal(mu, sigma) truncated to [0, Inf): mu + sigma*Z, Z standard normal truncated to [-mu/sigma, Inf)
                    if bDist(2,i) <= 0 % sigma>0
                        Bmtx(i,:) = NaN;
                    else
                        Bmtx(i,:) = (trandn(-bDist(1,i)./bDist(2,i).*ones(sim2,1),Inf(sim2,1)).*bDist(2,i)+bDist(1,i))';
                    end
                end                
            case 31 % Poisson % lambda
                for i = 1:sim1
                    Bmtx(i,:) = random('Poisson',bDist(1,i),[1,sim2]);
                end
            case 32 % negative binomial % R, P
                for i = 1:sim1
                    Bmtx(i,:) = random('nbin',bDist(1,i),bDist(2,i),[1,sim2]);
                end
        end
        
        if INPUT.Spike % structural zeros: for parameter draw i each WTP draw is 0 with probability pSpike(i)
            tSpike = random('unif',0,1,[sim1,sim2]) < repmat(pSpike(:),[1,sim2]);
            Bmtx(~isnan(Bmtx) & tSpike) = 0;
        end

        if INPUT.Censor0 % observed WTP = max(WTP*,0)
            Bmtx(Bmtx<0) = 0;
        end
% %         stats1 = [nanmean(Bmtx(:)) nanstd(Bmtx(:)) nanmedian(Bmtx(:)) quantile((Bmtx(:)),0.025) quantile((Bmtx(:)),0.975)];
        % stats1 = nanmedian([nanmean(Bmtx,2), nanstd(Bmtx,[],2), nanmedian(Bmtx,2), quantile(Bmtx,0.025,2), quantile(Bmtx,0.975,2),nanmean(Bmtx<=0,2)],1);
        % stats2 = nanstd([nanmean(Bmtx,2), nanstd(Bmtx,[],2), nanmedian(Bmtx,2), quantile(Bmtx,0.025,2), quantile(Bmtx,0.975,2),nanmean(Bmtx<=0,2)],[],1);
        % stats31 = quantile([nanmean(Bmtx,2), nanstd(Bmtx,[],2), nanmedian(Bmtx,2), quantile(Bmtx,0.025,2), quantile(Bmtx,0.975,2),nanmean(Bmtx<=0,2)],0.025,1);
        % stats32 = quantile([nanmean(Bmtx,2), nanstd(Bmtx,[],2), nanmedian(Bmtx,2), quantile(Bmtx,0.025,2), quantile(Bmtx,0.975,2),nanmean(Bmtx<=0,2)],0.975,1);

        % statistics of the simulated (observed) WTP for each parameter draw (rows of Bmtx); reported: median over the
        % parameter draws (value), their standard deviation (s.e.) and 2.5% and 97.5% quantiles (95% c.i.)
        StatsDraws = [nanmean(Bmtx,2), nanstd(Bmtx,[],2), nanmedian(Bmtx,2), quantile(Bmtx,0.025,2), quantile(Bmtx,0.1,2), quantile(Bmtx,0.25,2),quantile(Bmtx,0.33,2),quantile(Bmtx,0.66,2),quantile(Bmtx,0.75,2),quantile(Bmtx,0.9,2),quantile(Bmtx,0.975,2),nanmean(Bmtx<=0,2)];
        NoWTP_tmp = all(isnan(Bmtx),2); % parameter draws outside the parameter space give no WTP: left out of the probabilities too (NaN <= 0 is false, so they counted as draws without any WTP <= 0)
        StatsDraws(NoWTP_tmp,end) = NaN;
        stats_out(1,2:7+6) = {'mean','s.d.','median','q0.025','q0.1','q0.25','q0.33','q0.66','q0.75','q0.9','q0.975','p(W <= 0)'};
        stats = [nanmedian(StatsDraws,1); nanstd(StatsDraws,[],1); quantile(StatsDraws,0.025,1); quantile(StatsDraws,0.975,1)];
        % the mean of a distribution with a heavy right tail depends on rare large values that most samples of sim2 draws do not
        % contain, so the median of the sample means is too low (log-logistic with sigma = 0.8: by 20%); the value reported is
        % the median of the exact means
        MeanDraws = NaN(sim1,1);
        for i = 1:sim1
            MeanDraws(i) = MeanWTP(dist,bDist(:,i),INPUT.Censor0);
        end
        if INPUT.Spike
            MeanDraws = (1-pSpike(:)).*MeanDraws;
        end
        stats(1,1) = nanmedian(MeanDraws);
        if INPUT.Spike % probability of the spike (structural zero), column 13 as before
            stats = [stats, [median(pSpike); std(pSpike); quantile(pSpike,0.025); quantile(pSpike,0.975)]]; %#ok<AGROW> % median, as the other columns
            stats_out(1,end+1) = {'p.spike'};
        end
        if INPUT.Spike || INPUT.Censor0 % model with a mass at 0: probability of WTP = 0 (last column)
            P0Draws = nanmean(Bmtx==0,2);
            P0Draws(NoWTP_tmp) = NaN;
            stats = [stats, [nanmedian(P0Draws); nanstd(P0Draws); quantile(P0Draws,0.025); quantile(P0Draws,0.975)]]; %#ok<AGROW>
            stats_out(1,end+1) = {'p(W = 0)'};
        end
        
        stats_out(2:5,1) = {'value','s.e.','lower 95% c.i.','upper 95% c.i.'};
        stats_out(2:5,2:size(stats,2)+1) = num2cell(stats);
        
        Results.stats = stats;
        Results.stats_out = stats_out;       
       
        fprintf('\n\n%s\n','Fitted distribution descriptive statistics:')
        [~,mCW3] = CellColumnWidth(stats_out); % width and max width of each column
        fprintf('%*s',mCW3(1)+spacing2,stats_out{1,1})
        for k = 2:size(stats_out,2)
            fprintf('%*s',mCW3(k)+spacing2+precision,stats_out{1,k})
        end
        fprintf('\n')
        for j = 2:size(stats_out,1)
            fprintf('%-*s',mCW3(1)+spacing2,stats_out{j,1})
            for k = 2:size(stats_out,2)
                fprintf('% *.*f',mCW3(k)+spacing2+precision,precision,stats_out{j,k})
            end
            fprintf('\n')
        end

%         if isfield(INPUT,'PlotDist') && ~isempty(INPUT.PlotDist) && INPUT.PlotDist == 1
%             hist(Bmtx(:),750)
%             minBound = min([INPUT.bounds(isfinite(INPUT.bounds(:,1)),1);0]);
%             maxBound = max([INPUT.bounds(isfinite(INPUT.bounds(:,2)),1);INPUT.bounds(isfinite(INPUT.bounds(:,1)),1)]);
%             set(gca,'XLim', [minBound,maxBound])
%             set(gca,'YTick', [])
%         end
        
    end
end


function b = BActiveFill(bActive,b0,BActive)
% full parameter vector: active parameters (BActive = 1) from bActive, fixed ones (BActive = 0) from b0
b = b0;
b(BActive) = bActive;



function [beta,fval,flag,out,lambda,grad,hess] = RunOptimizer(Obj,bStart,A,C,nonlcon,OptimOpt,ParScale)
% fmincon for the parameters divided by ParScale; inputs and outputs in the units of the data
if ~isempty(nonlcon)
    nonlcon = @(b) nonlcon(b.*ParScale);
end
[beta,fval,flag,out,lambda,grad,hess] = fmincon(@(b) Obj(b.*ParScale),bStart(:)./ParScale,bsxfun(@times,A,ParScale'),C,[],[],[],[],nonlcon,OptimOpt);
beta = beta.*ParScale;
grad = grad./ParScale;
hess = hess./(ParScale*ParScale');



function Results = KeepBetter(Results,Optimizer,bStart,b0,BActive)
% another run of the optimizer from bStart (active parameters); its solution replaces the one in Results if it is better
[beta, fval, flag, out, lambda, grad, hess] = Optimizer(bStart);
if fval < Results.fval - 1e-9*abs(Results.fval)
    Results.beta = beta; Results.fval = fval; Results.flag = flag; Results.out = out;
    Results.lambda = lambda; Results.grad = grad; Results.hess = hess;
    Results.b0 = reshape(BActiveFill(bStart,b0,BActive),[],1);
end



function stop = OutputScaled(x,optimvalues,state,ObjScale,ParScale)
% outputf of Tools with the values of -LL and the parameters in the units of the data (the optimizer works with -LL/ObjScale
% and the parameters divided by ParScale)
x = x(:).*ParScale;
optimvalues.fval = optimvalues.fval*ObjScale;
if isfield(optimvalues,'firstorderopt')
    optimvalues.firstorderopt = optimvalues.firstorderopt*ObjScale;
end
stop = outputf(x,optimvalues,state);



function f = LLNoFloor(b,LLfun0,LLhat,AtFloor)
% log-likelihood contributions without the floor of INPUT.RealMin = 1 (for the numerical derivatives); those at the
% floor (or at the cap of a probability at 1) at the estimates keep the value they have there
f = LLfun0(b);
f(AtFloor) = LLhat(AtFloor);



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



function [c,ceq] = NonLinCon(b,Anl,Cnl,b0,BActive,ExpB)
% constraints involving parameters with ExpB = 1: Anl*b_e <= Cnl, b_e = full parameter vector with exp() of the ExpB parameters
bFull = BActiveFill(b,b0,BActive);
bFull = bFull(:);
bFull(ExpB(:)) = exp(bFull(ExpB(:)));
c = Anl*bFull - Cnl;
ceq = [];

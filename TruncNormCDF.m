function p = TruncNormCDF(x, mu, sigma, a, b)
% CDF of the normal distribution N(mu, sigma^2) truncated to [a, b], evaluated at x:
% (Phi((x-mu)/sigma) - Phi((a-mu)/sigma)) / (Phi((b-mu)/sigma) - Phi((a-mu)/sigma)), 0 below a, 1 above b.
%         mu - location (mean of the untruncated normal)
%         sigma - scale (st.dev. of the untruncated normal)
%         a - lower truncation point
%         b - upper truncation point

Fa = normcdf((a-mu)./sigma);
Fb = normcdf((b-mu)./sigma);
p = (normcdf((x-mu)./sigma) - Fa) ./ (Fb - Fa);
p = min(max(p,0),1);

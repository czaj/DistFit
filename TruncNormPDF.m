function p = TruncNormPDF(x, mu, sigma, a, b)
% density of the normal distribution N(mu, sigma^2) truncated to [a, b], evaluated at x (0 outside [a, b]):
% phi((x-mu)/sigma) / sigma / (Phi((b-mu)/sigma) - Phi((a-mu)/sigma))
%         mu - location (mean of the untruncated normal)
%         sigma - scale (st.dev. of the untruncated normal)
%         a - lower truncation point
%         b - upper truncation point

p = normpdf((x-mu)./sigma) ./ (sigma.*(normcdf((b-mu)./sigma) - normcdf((a-mu)./sigma)));
p(x < a | x > b) = 0;

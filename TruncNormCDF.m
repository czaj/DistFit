function p = TruncNormCDF(x, mu, sigma, a, b)
% CDF of the normal distribution N(mu, sigma^2) truncated to [a, b], evaluated at x:
% (Phi((x-mu)/sigma) - Phi((a-mu)/sigma)) / (Phi((b-mu)/sigma) - Phi((a-mu)/sigma)), 0 below a, 1 above b.
% Computed with upper-tail probabilities Phi(-t) when (a-mu)/sigma > 0, so that truncation far in the upper
% tail does not give 0/0.
%         mu - location (mean of the untruncated normal)
%         sigma - scale (st.dev. of the untruncated normal)
%         a - lower truncation point
%         b - upper truncation point

x = x(:);
mu = mu(:).*ones(size(x));
sigma = sigma(:).*ones(size(x));
ta = (a - mu)./sigma;
tb = (b - mu)./sigma;
tx = min(max((x - mu)./sigma, ta), tb);
p = zeros(size(x));
U = ta > 0; % upper tail: (Phi(-ta) - Phi(-tx)) / (Phi(-ta) - Phi(-tb)), with Phi(-t) = 0.5*erfcx(t/sqrt(2))*exp(-t^2/2)
if any(U)
    Q = @(t) 0.5*erfcx(t/sqrt(2)); % Phi(-t)*exp(t^2/2)
    num = Q(ta(U)) - Q(tx(U)).*exp(-(tx(U).^2 - ta(U).^2)/2);
    den = Q(ta(U)) - Q(tb(U)).*exp(-(tb(U).^2 - ta(U).^2)/2);
    p(U) = num./den;
end
p(~U) = (normcdf(tx(~U)) - normcdf(ta(~U))) ./ (normcdf(tb(~U)) - normcdf(ta(~U)));
p = min(max(p,0),1);

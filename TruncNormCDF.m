function p = TruncNormCDF(x, mu, sigma, a, b, tail)
% CDF of the normal distribution N(mu, sigma^2) truncated to [a, b], evaluated at x:
% (Phi((x-mu)/sigma) - Phi((a-mu)/sigma)) / (Phi((b-mu)/sigma) - Phi((a-mu)/sigma)), 0 below a, 1 above b.
% Computed with upper-tail probabilities Phi(-t) when (a-mu)/sigma > 0, so that truncation far in the upper
% tail does not give 0/0.
%         mu - location (mean of the untruncated normal)
%         sigma - scale (st.dev. of the untruncated normal)
%         a - lower truncation point
%         b - upper truncation point
%         tail - optional: 'upper' returns the upper-tail probability 1 - CDF, computed directly
%                (accurate where the CDF is close to 1)

x = x(:);
mu = mu(:).*ones(size(x));
sigma = sigma(:).*ones(size(x));
ta = (a - mu)./sigma;
tb = (b - mu)./sigma;
tx = min(max((x - mu)./sigma, ta), tb);
p = zeros(size(x));
U = ta > 0; % upper tail: (Phi(-ta) - Phi(-tx)) / (Phi(-ta) - Phi(-tb)), with Phi(-t) = 0.5*erfcx(t/sqrt(2))*exp(-t^2/2)
if nargin > 5 && strcmp(tail,'upper') % 1 - CDF = (Phi(-tx) - Phi(-tb)) / (Phi(-ta) - Phi(-tb))
    if any(U)
        Q = @(t) 0.5*erfcx(t/sqrt(2)); % Phi(-t)*exp(t^2/2)
        num = Q(tx(U)).*exp(-(tx(U).^2 - ta(U).^2)/2) - Q(tb(U)).*exp(-(tb(U).^2 - ta(U).^2)/2);
        den = Q(ta(U)) - Q(tb(U)).*exp(-(tb(U).^2 - ta(U).^2)/2);
        p(U) = num./den;
    end
    p(~U) = (normcdf(-tx(~U)) - normcdf(-tb(~U))) ./ (normcdf(tb(~U)) - normcdf(ta(~U)));
    p = min(max(p,0),1);
    return
end
if any(U)
    Q = @(t) 0.5*erfcx(t/sqrt(2)); % Phi(-t)*exp(t^2/2)
    num = Q(ta(U)) - Q(tx(U)).*exp(-(tx(U).^2 - ta(U).^2)/2);
    den = Q(ta(U)) - Q(tb(U)).*exp(-(tb(U).^2 - ta(U).^2)/2);
    p(U) = num./den;
end
p(~U) = (normcdf(tx(~U)) - normcdf(ta(~U))) ./ (normcdf(tb(~U)) - normcdf(ta(~U)));
p = min(max(p,0),1);

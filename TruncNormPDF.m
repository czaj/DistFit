function p = TruncNormPDF(x, mu, sigma, a, b)
% density of the normal distribution N(mu, sigma^2) truncated to [a, b], evaluated at x (0 outside [a, b]):
% phi((x-mu)/sigma) / sigma / (Phi((b-mu)/sigma) - Phi((a-mu)/sigma)); computed with upper-tail probabilities
% when (a-mu)/sigma > 0, so that truncation far in the upper tail does not give 0/0.
%         mu - location (mean of the untruncated normal)
%         sigma - scale (st.dev. of the untruncated normal)
%         a - lower truncation point
%         b - upper truncation point

x = x(:);
mu = mu(:).*ones(size(x));
sigma = sigma(:).*ones(size(x));
ta = (a - mu)./sigma;
tb = (b - mu)./sigma;
tx = (x - mu)./sigma;
p = zeros(size(x));
U = ta > 0;
if any(U)
    Q = @(t) 0.5*erfcx(t/sqrt(2)); % Phi(-t)*exp(t^2/2)
    den = Q(ta(U)) - Q(tb(U)).*exp(-(tb(U).^2 - ta(U).^2)/2); % (Phi(-ta) - Phi(-tb))*exp(ta^2/2)
    p(U) = exp(-(tx(U).^2 - ta(U).^2)/2)/sqrt(2*pi) ./ (sigma(U).*den);
end
p(~U) = normpdf(tx(~U)) ./ (sigma(~U).*(normcdf(tb(~U)) - normcdf(ta(~U))));
p(x < a | x > b) = 0;

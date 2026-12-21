function bounds = payment_card(w, cuts, zeros_mode)
% payment-card intervals [l, u) (l paid, u not) containing each WTP w, for cut points cuts (increasing, from 0);
% the last interval is [cuts(end), Inf)
% zeros_mode: 'card'  (default) - a zero is an answer "0": [0 cuts(2)), like any WTP below cuts(2)
%             'exact' - zeros are known (e.g. from a separate question): [0 0]; a positive WTP below cuts(2) is
%                       [realmin cuts(2)), i.e. 0 < WTP < cuts(2)
if nargin < 3
    zeros_mode = 'card';
end
w = w(:);
edges = [cuts(:); Inf];
bounds = zeros(numel(w), 2);
for i = 1:numel(w)
    k = find(w(i) >= edges, 1, 'last');
    bounds(i, :) = [edges(k), edges(k+1)];
end
if strcmp(zeros_mode, 'exact')
    bounds(w <= 0, :) = 0;
    bounds(w > 0 & bounds(:,1) == 0, 1) = realmin;
end
end

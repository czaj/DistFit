function bounds = payment_card(w, cuts)
% interval (l, u] of the payment card that contains each positive WTP w; zeros -> [0 0]
% cuts: increasing cut points starting at 0, e.g. [0 5 10 20 50 100 200 500]; last interval (cuts(end), Inf]
w = w(:);
bounds = zeros(numel(w), 2);
edges = [cuts(:); Inf];
for i = 1:numel(w)
    if w(i) <= 0
        bounds(i, :) = [0 0];
    else
        k = find(w(i) <= edges, 1);
        bounds(i, :) = [edges(k-1), edges(k)];
    end
end
end

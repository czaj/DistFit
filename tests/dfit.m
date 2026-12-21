function R = dfit(INPUT, dist, b0)
% DistFit without console output (for tests)
if nargin < 3
    b0 = [];
end
[~, R] = evalc('DistFit(INPUT, dist, b0)'); %#ok<ASGLU>
end

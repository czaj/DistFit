function T = tcheck(T, name, pass, detail)
% append one check to the test table T (struct array with fields name, pass, detail)
if nargin < 4
    detail = '';
end
T(end+1) = struct('name', name, 'pass', logical(pass), 'detail', detail);
end

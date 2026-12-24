function [T, allpass] = run_tests(toolsdir, masterdir, logfile)
% Runs the DistFit tests (synthetic data only) and prints a summary.
%
% toolsdir  - folder of the Tools repository (cprintf, rgb, pv, numdiff, outputf, CellColumnWidth, DERIVESTsuite)
% masterdir - optional: another copy of DistFit for the regression test (e.g. git archive of origin/master)
% logfile   - optional: file for the summary
%
% Example:
%   run_tests('C:\...\GitHub\Tools', '', 'tests_log.txt')

if nargin < 2
    masterdir = '';
end
if nargin < 3
    logfile = '';
end
testsdir = fileparts(mfilename('fullpath'));
addpath(toolsdir, fullfile(toolsdir, 'DERIVESTsuite'));
addpath(fileparts(testsdir), '-begin');
addpath(testsdir);
warning('off', 'MATLAB:nearlySingularMatrix');

T = tnew();
groups = {'test_ll_by_hand', @test_ll_by_hand; 'test_audit_fixes', @test_audit_fixes; 'test_audit_fixes2', @test_audit_fixes2; 'test_units', @test_units; ...
    'test_recovery', @test_recovery; 'test_regression', @() test_regression(masterdir)};
for g = 1:size(groups, 1)
    t0 = tic;
    try
        Tg = groups{g, 2}();
    catch err
        Tg = tcheck(tnew(), [groups{g, 1}, ': error'], false, getReport(err, 'basic'));
    end
    fprintf('%s: %d checks, %d failed (%.0f s)\n', groups{g, 1}, numel(Tg), sum(~[Tg.pass]), toc(t0));
    T = [T, Tg]; %#ok<AGROW>
end

allpass = all([T.pass]);
lines = {sprintf('DistFit tests, %s, MATLAB %s', datestr(now, 'yyyy-mm-dd HH:MM'), version), ...
    sprintf('DistFit: %s', which('DistFit')), ''};
for i = 1:numel(T)
    lines{end+1} = sprintf('[%s] %s', ifelse(T(i).pass, 'PASS', 'FAIL'), T(i).name); %#ok<AGROW>
    if ~isempty(T(i).detail)
        lines{end+1} = ['       ', T(i).detail]; %#ok<AGROW>
    end
end
lines{end+1} = '';
lines{end+1} = sprintf('%d checks, %d passed, %d failed', numel(T), sum([T.pass]), sum(~[T.pass]));
fprintf('%s\n', lines{:});
if ~isempty(logfile)
    fid = fopen(logfile, 'w', 'n', 'UTF-8');
    fprintf(fid, '%s\n', lines{:});
    fclose(fid);
end
end

function s = ifelse(c, a, b)
if c, s = a; else, s = b; end
end

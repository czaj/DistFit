clear all; clc; %#ok<CLALL>
DATA = load('data.mat');

DATA.ROK_UR(DATA.ROK_UR == 9997) = NaN;

DATA.WTPfpU(DATA.WTPfpU == 401) = Inf;
DATA.WTPhpU(DATA.WTPhpU == 401) = Inf;

INPUT.bounds = [DATA.WTPfpL DATA.WTPfpU];
% 1-400 €  month or less, 2-600 - 800 €  month, 3-800 - 1000 €  month, 4-1000 - 1600 € month, 5-1600  € month or more

DATA.inc_norm = DATA.INCOME;
DATA.inc_norm(~isnan(DATA.INCOME)) = (DATA.INCOME(~isnan(DATA.INCOME)) - mean(DATA.INCOME(~isnan(DATA.INCOME)))) ./ std(DATA.INCOME(~isnan(DATA.INCOME)));
% INPUT.X = [2015-DATA.ROK_UR, DATA.EDU==2, DATA.EDU==3,DATA.EDU==4,DATA.inc_norm];
% INPUT.NamesX = {'age','edu = 2','edu = 3','edu = 4','income normalized'};
% INPUT.X = [2015-DATA.ROK_UR, DATA.inc_norm];
% INPUT.NamesX = {'age','income normalized'};

% Intervals are [l, u): l is paid, u is not. The lowest payment-card category [0 5] ("0" chosen) includes WTP = 0,
% so with a spike (or censoring at 0) it receives the probability of WTP = 0 (see README, "Coding the responses").

INPUT.Spike = 1; % zero inflation: probability mass (spike) at WTP = 0
% INPUT.Censor0 = 1; % censoring at 0 (observed WTP = max(WTP*,0)); distributions 0-6 only

INPUT.HessEstFix = 3; % covariance matrix: 3 - observed Hessian (default), 2 - BHHH (DERIVEST Jacobian), 1 - BHHH (finite differences), 0 - retained from fmincon
INPUT.SimStats = 1; % simulate descriptive statistics of the distribution

% INPUT.WT = rand(size(INPUT.bounds,1),1); % weight observations

Distributions = {...
    0  'Normal'; ...
    1  'Logistic'; ...
    2  'Extreme_Value'; ...
    3  'Generalized_Extreme_Value'; ...
    4  'tLocationScale'; ...
    5  'Uniform'; ...
    6  'Johnson_SU'; ...
    
    10  'Exponential'; ...
    11  'Lognormal'; ...
    12  'Loglogistic'; ...
    13  'Weibull'; ...
    14  'Rayleigh'; ...
    15  'Gamma'; ...
    16  'BirnbaumSaunders'; ...
    17  'Generalized_Pareto'; ...
    18  'Inverse_Gaussian'; ...
    19  'Nakagami'; ...
    20  'Rician'; ...
    21  'Johnson_SB'; ...
    22  'Johnson_SL'; ...
    
    31  'Poisson'; ...
    32  'Negative_Binomial'
    };


% this is for testing:
INPUT.bounds(2029,2) = Inf;
INPUT.bounds(2028,2) = 0;
INPUT.bounds(2027,1) = -Inf;

for i = 1:size(Distributions,1);
    Results.(Distributions{i,2}) = DistFit(INPUT,Distributions{i,1});
end

for i = 1:size(Distributions,1);
    LL(i,1:2) = {Distributions{i,2}, Results.(Distributions{i,2}).fval}; %#ok<SAGROW>
end

% comparison of the distributions (the same data and the same treatment of zeros), the lowest AIC first
[~,Order] = sort(cellfun(@(x) Results.(x).AIC, Distributions(:,2)));
fprintf('\n%-28s%14s%12s%12s%6s%12s\n','Distribution','LL','AIC/n','BIC/n','k','exit flag')
for i = Order'
    fprintf('%-28s%14.4f%12.4f%12.4f%6d%12d\n',Distributions{i,2},Results.(Distributions{i,2}).ModelDiagnostics([1:3,5]),Results.(Distributions{i,2}).flag)
end
fprintf('\n')

for i = 1:size(Distributions,1);
    
    % the results table of each distribution is saved in the current folder (no Excel needed); the full path of the
    % file is printed ("Results saved to: ...") and kept in Results.<distribution>.OutputFile
    Results.(Distributions{i,2}).OutputFile = xlsResults(['DistFit',Distributions{i,2},'.xls'], Results.(Distributions{i,2}).R_out);
    
% % If the Excel file with the same name exists, its first worksheet will
% % be cleared.
% if exist(fullfile(pwd,['DistFit',Distributions{i,2},'.xls'])) == 2;
%     Excel = actxserver('Excel.Application');
%     Workbook = Excel.Workbooks.Open(fullfile(pwd,['DistFit',Distributions{i,2},'.xls']));
%     Excel.ActiveWorkBook.Sheets.Item(1).Cells.Clear;
%     Workbook.Save;
%     Excel.Workbook.Close;
%     invoke(Excel, 'Quit');
%     delete(Excel)
% end
% 
% xlswrite(['DistFit',Distributions{i,2},'.xls'], Results.(Distributions{i,2}).R_out)
% 
% Excel = actxserver('Excel.Application');
% Workbook = Excel.Workbooks.Open(fullfile(pwd,['DistFit',Distributions{i,2},'.xls']));
% Worksheet = Workbook.Sheets.Item(1);
% 
% Worksheet.Columns.Item(1).columnWidth = 14;
% Worksheet.Columns.Item(3).columnWidth = 3;
% Worksheet.Columns.Item(7).columnWidth = 3;
% Worksheet.Columns.Item(11).columnWidth = 3;
% 
% % hExcel.Cells.Select;
% % hExcel.Cells.EntireColumn.AutoFit;
% 
% Worksheet.Activate;
% ActiveWorksheetRange = Excel.Activesheet.get('Range','A:Z');
% ActiveWorksheetRange.NumberFormat = '0,0000'; % If Excel uses dots as decimal places, this should be adjusted here.
% 
% Workbook.Save
% Workbook.Close
% Excel.Quit
end
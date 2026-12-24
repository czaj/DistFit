function xls = xlsResults(xlsname, content, UseExcel)
% xlsResults saves a results table (Results.R_out of DistFit) in a spreadsheet file.
%
%   xlsResults(xlsname, content)
%   xls = xlsResults(xlsname, content)
%   xls = xlsResults(xlsname, content, UseExcel)
%
% xlsname  - the name of the file, e.g. 'DistFitNormal.xls' (.xls, .xlsx or .xlsm; .xls is added to a name
%            without an extension). A name without a folder is relative to the current folder.
% content  - what will be saved: a cell array of text and numbers (empty cells and NaN stay empty)
% UseExcel - optional: 1 - set column widths and the number format through Excel after writing, 0 - never.
%            Default: 1 only when MATLAB runs with its desktop on Windows, otherwise 0.
% xls      - the full path of the file that was written, '' if it could not be written (a warning says why)
%
% The file is written by MATLAB itself (writecell), so Excel is not needed: the function also works in batch
% mode (matlab -batch), in a session without a desktop user and on Linux and macOS. If a file with the same
% name exists, its first worksheet is cleared and filled anew; other worksheets are kept.
%
% With UseExcel = 1 the widths of columns A, C, G and K and a number format with four decimal places are then
% set through Excel (COM automation, Windows with Excel only). If that is not possible the file stays as it was
% written; the function does not stop because of it.
%
% The last line printed is "Results saved to: <full path>" (a link that opens the file in the MATLAB desktop
% on Windows, if printOutputLinks of the Tools repository is on the path).

xls = '';
if nargin < 2
    error('DistFit:xlsResults:NotEnoughInputs','xlsResults(xlsname, content): the file name and the table to save are required')
end
if isstring(xlsname) && isscalar(xlsname)
    xlsname = char(xlsname);
end
if ~ischar(xlsname) || isempty(xlsname) || size(xlsname,1) ~= 1
    error('DistFit:xlsResults:FileName','xlsname must be a file name (character vector), e.g. ''DistFitNormal.xls''')
end
if ~iscell(content)
    content = num2cell(content);
end
if nargin < 3 || isempty(UseExcel)
    % in batch mode or in a session without a desktop user Excel can wait for a dialog that nobody sees
    UseExcel = ispc && usejava('desktop');
end
UseExcel = isequal(UseExcel,1) || isequal(UseExcel,true);

% full path: a relative name refers to the current folder (as it always did); as xlswrite did, .xls is added to a name without an extension
[folder,name,ext] = fileparts(xlsname);
if isempty(ext)
    ext = '.xls';
end
if isempty(folder)
    folder = pwd;
elseif isempty(regexp(folder,'^([A-Za-z]:|[\\/])','once')) % not C:..., \\server\... or /...
    folder = fullfile(pwd,folder);
end
fullname = fullfile(folder,[name,ext]);

% write the table (no Excel needed)
try
    if exist(fullname,'file') == 2
        try
            writecell(content,fullname,'WriteMode','overwritesheet','AutoFitWidth',~UseExcel) % the first worksheet is cleared, other worksheets stay
        catch
            writecell(content,fullname,'WriteMode','replacefile','AutoFitWidth',~UseExcel) % not a workbook (e.g. text that xlswrite wrote without Excel)
        end
    else
        writecell(content,fullname,'AutoFitWidth',~UseExcel) % columns as wide as their content, unless Excel sets the widths below
    end
catch err
    warning('DistFit:xlsResults:WriteFailed','The results could not be saved to %s: %s',fullname,err.message)
    if nargout == 0
        clear xls
    end
    return
end
xls = fullname;

% column widths and number format through Excel; never an error
if UseExcel
    Excel = [];
    try
        Excel = actxserver('Excel.Application');
        Excel.DisplayAlerts = false;
        Workbook = Excel.Workbooks.Open(fullname);
        Worksheet = Workbook.Sheets.Item(1);
        Worksheet.Columns.Item(1).ColumnWidth = 14;
        Worksheet.Columns.Item(3).ColumnWidth = 3;
        Worksheet.Columns.Item(7).ColumnWidth = 3;
        Worksheet.Columns.Item(11).ColumnWidth = 3;
        try
            DecimalSeparator = get(Excel,'International',3); % the decimal separator of this Excel: the format is '0,0000' or '0.0000'
            Range = get(Worksheet,'Range','A:Z');
            Range.NumberFormat = ['0',DecimalSeparator,'0000'];
        catch
        end
        Workbook.Save;
        Workbook.Close(false);
    catch
    end
    try
        if ~isempty(Excel)
            Excel.Quit;
            delete(Excel);
        end
    catch
    end
end

% where the results are: the last line of the output
if exist('printOutputLinks','file') == 2
    printOutputLinks(xls);
else
    fprintf('Results saved to: %s\n',xls);
end
if nargout == 0
    clear xls
end

function d = drag_data_dir()
% DRAG_DATA_DIR  Folder holding the input .mat/.nc files (and where figures are written).
%   Order of precedence:
%     1. environment variable DRAG_DATA_DIR, e.g. setenv('DRAG_DATA_DIR','/path/to/data')
%     2. <repo>/data
d = getenv('DRAG_DATA_DIR');
if isempty(d)
    d = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'data');
end
if ~isfolder(d)
    error('drag_data_dir:notFound', ...
        'Data folder "%s" not found. Put the input files there or set DRAG_DATA_DIR.', d);
end
end

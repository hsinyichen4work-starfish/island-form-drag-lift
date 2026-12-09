% SETUP_PATHS  Run once per MATLAB session from the repository root.
%   Adds the helper functions to the path. Input data are read from
%   <repo>/data unless the environment variable DRAG_DATA_DIR is set.
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'), fullfile(root, 'functions', 'third_party'));
addpath(fullfile(root, 'figures'), fullfile(root, 'added_mass'));
fprintf('Paths set. Data folder: %s\n', drag_data_dir());
clear root

function [outDir, repoRoot] = paper1_setup()
%PAPER1_SETUP Paths and output folder shared by the scripts of this folder.
%
% Adds the validated three-wire runtime to the MATLAB path and returns the
% folder in which the scripts write their text reports (results/paper1/,
% which is not tracked by Git).

here = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(here));
legacy = fullfile(repoRoot, 'matlab', 'legacy', 'runtime', 'three_wire_validation');
assert(exist(legacy, 'dir') == 7, 'Folder not found: %s', legacy);
addpath(legacy);
outDir = fullfile(repoRoot, 'results', 'paper1');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
end

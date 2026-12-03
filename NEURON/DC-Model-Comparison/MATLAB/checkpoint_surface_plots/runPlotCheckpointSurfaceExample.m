%% runPlotCheckpointSurfaceExample.m
% Example driver for plotting checkpoint snapshot surfaces.
%
% Folder structure expected:
%
% checkpointRoot/
%   checkpoint_000001/
%       COMPLETE
%       checkpoint_000001.json
%       snapshot_t00001000ms.csv
%   checkpoint_000002/
%       COMPLETE
%       checkpoint_000002.json
%       snapshot_t00002000ms.csv
%   ...
%
% Each snapshot CSV should have one row and columns like:
%   t_ms
%   dt_ms
%   bellinger_aFiber_comp110_Vm_mV
%   bellinger_aFiber_comp110_ki_mM
%   tigerholm_cFiber_comp344_Vm_mV
%   etc.

clear; clc;

%% Select checkpoint root directory
% checkpointRoot = uigetdir(pwd, "Select checkpoint root folder");
% 
% if isequal(checkpointRoot, 0)
%     error("No folder selected.");
% end

dataDir = "C:\GitHub\FiberModeling\NEURON\DC-Model-Comparison\data\";
available_expDirs = dir(dataDir);
selExp = available_expDirs(end);
expDir = dataDir+selExp.name+"\";
sim = "dc";

checkpointRoot = expDir+sim+"\checkpoints\";

%% List available fiber/variable combinations
varTable = listCheckpointSurfaceVariables(checkpointRoot);
disp(varTable);

%% Choose what to plot
% These should match the Fiber and Variable columns shown in varTable.
fiberName = "bellinger_aFiber";
variableName = "Vm_mV";

%% Load surface matrix from checkpoint snapshots
S = loadCheckpointSurfaceData( ...
    checkpointRoot, ...
    fiberName, ...
    variableName, ...
    "TimeSource", "csv", ...
    "FiberMatch", "exact", ...
    "VariableMatch", "exact" ...
);

%% Plot as 2D surface/heatmap view
figure;
plotCheckpointSurface(S, ...
    "ViewMode", "heatmap", ...
    "ColorMapName", "turbo" ...
);

%% Plot as 3D surface
figure;
plotCheckpointSurface(S, ...
    "ViewMode", "surface", ...
    "ColorMapName", "turbo" ...
);

%% Optional: export the assembled surface matrix to CSV
% writeSurfaceMatrixCsv(S, fullfile(checkpointRoot, fiberName + "_" + variableName + "_surface_matrix.csv"));
